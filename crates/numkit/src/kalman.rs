//! Exact linear state estimation with independent scalar measurements.

use alloc::vec::Vec;

use crate::{ConversionError, Rational};

/// Exact residual, predicted measurement variance and update weights
/// for an accepted measurement.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct KalmanInnovation {
    /// Observed value minus the prediction from the prior mean.
    pub residual: Rational,
    /// Prior measurement variance including the independent noise.
    pub variance: Rational,
    /// Add each gain times the residual to the corresponding prior mean.
    pub gain: Vec<Rational>,
}

/// A small linear Kalman filter using exact rational arithmetic.
///
/// Initialize with an n-vector and an n × n covariance in row-major order.
/// Use [`Self::predict`] for a time step and [`Self::observe`] for one
/// scalar measurement. Process and sensor noises must be independent of
/// prior state errors and each other. Pass independent observations in
/// sequence, without a prediction between them. All operations are exact
/// within the component budget. An error leaves the filter unchanged.
///
/// ```
/// use numkit::{Rational as R, RationalKalman};
///
/// // Estimate a constant with prior mean 0 and variance 1. A reading
/// // of 6 with noise variance 2 receives one third of the weight.
/// let mut state = RationalKalman::new(&[R::ZERO], &[R::ONE])?;
/// let update = state.observe(&[R::ONE], &R::from_integer(6), &R::from_integer(2))?;
/// assert_eq!(update.gain, [R::new(1, 3)?]);
/// assert_eq!(state.mean(), &[R::from_integer(2)]);
/// assert_eq!(state.covariance(), &[R::new(2, 3)?]);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct RationalKalman {
    /// Current state estimate in component order.
    mean: Vec<Rational>,
    /// Symmetric positive semidefinite state covariance in row-major order.
    covariance: Vec<Rational>,
}

impl RationalKalman {
    /// Largest number of state components.
    pub const MAX_DIMENSION: usize = 16;

    /// Maximum bit length of each reduced numerator magnitude and denominator
    /// in the inputs, intermediate rational results and outputs. An individual
    /// rational operation may use larger integer temporaries.
    pub const MAX_COMPONENT_BITS: usize = 4096;

    /// Copy a prior mean and a symmetric positive semidefinite covariance.
    /// Validation costs O(n³) rational operations and O(n²) storage.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for an empty mean, a mismatched
    /// matrix shape or an invalid covariance. Exceeding [`Self::MAX_DIMENSION`]
    /// or [`Self::MAX_COMPONENT_BITS`] gives [`ConversionError::Range`].
    pub fn new(mean: &[Rational], covariance: &[Rational]) -> Result<Self, ConversionError> {
        let n = mean.len();
        if n == 0 {
            return Err(ConversionError::Invalid);
        }
        if n > Self::MAX_DIMENSION {
            return Err(ConversionError::Range);
        }
        check_slice(mean, n)?;
        check_covariance(covariance, n)?;
        Ok(Self {
            mean: mean.to_vec(),
            covariance: covariance.to_vec(),
        })
    }

    /// Current state mean, in the original component order.
    pub const fn mean(&self) -> &[Rational] {
        self.mean.as_slice()
    }

    /// Current state covariance, as an n × n row-major matrix.
    pub const fn covariance(&self) -> &[Rational] {
        self.covariance.as_slice()
    }

    /// Advance the mean to Fμ + b and covariance to FPFᵀ + Q.
    /// Supply the n × n transition F, the n-vector offset b and the
    /// symmetric positive semidefinite n × n process covariance Q.
    /// Both matrices are row-major. Costs O(n³) rational operations and
    /// O(n²) storage.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for incompatible lengths or an
    /// invalid covariance, or [`ConversionError::Range`] when inputs or
    /// intermediate results exceed [`Self::MAX_COMPONENT_BITS`].
    pub fn predict(
        &mut self,
        transition: &[Rational],
        offset: &[Rational],
        noise: &[Rational],
    ) -> Result<(), ConversionError> {
        let n = self.mean.len();
        check_slice(transition, n * n)?;
        check_slice(offset, n)?;
        check_covariance(noise, n)?;
        let mut mean = Vec::with_capacity(n);
        let mut covariance = Vec::with_capacity(n * n);
        for ((row, bias), q) in transition
            .chunks_exact(n)
            .zip(offset)
            .zip(noise.chunks_exact(n))
        {
            mean.push(bounded(dot(row, &self.mean)? + bias)?);
            // Symmetry gives (FP)ᵢᵀ = P Fᵢᵀ. Only one row is live at a time.
            let fp = times_vector(&self.covariance, row)?;
            for (other, term) in transition.chunks_exact(n).zip(q) {
                covariance.push(bounded(dot(&fp, other)? + term)?);
            }
        }
        *self = Self { mean, covariance };
        Ok(())
    }

    /// Incorporate one scalar measurement z with observation row h and
    /// independent noise variance r. Compute innovation variance S = hPhᵀ + r,
    /// gain K = Phᵀ/S, then μ′ = μ + K(z − hμ) and P′ = P − K(hP).
    /// A noiseless measurement is allowed if S is positive.
    /// Costs O(n²) rational operations and O(n²) storage.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for a wrong row length or negative
    /// noise variance and [`ConversionError::Range`] for components exceeding
    /// [`Self::MAX_COMPONENT_BITS`]. A zero innovation variance gives
    /// [`ConversionError::DivisionByZero`], even for a consistent repeat.
    pub fn observe(
        &mut self,
        row: &[Rational],
        measurement: &Rational,
        noise: &Rational,
    ) -> Result<KalmanInnovation, ConversionError> {
        let n = self.mean.len();
        check_slice(row, n)?;
        check(measurement)?;
        check(noise)?;
        if noise < &Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        let cross = times_vector(&self.covariance, row)?;
        let variance = bounded(dot(row, &cross)? + noise)?;
        if variance == Rational::ZERO {
            return Err(ConversionError::DivisionByZero);
        }
        let residual = bounded(measurement - dot(row, &self.mean)?)?;
        let mut gain = Vec::with_capacity(n);
        let mut mean = Vec::with_capacity(n);
        let mut covariance = Vec::with_capacity(n * n);
        for ((loading, center), prior) in cross
            .iter()
            .zip(&self.mean)
            .zip(self.covariance.chunks_exact(n))
        {
            let k = bounded(loading.checked_div(&variance)?)?;
            mean.push(bounded(center + bounded(&k * &residual)?)?);
            subtract_row(prior, &k, &cross, &mut covariance)?;
            gain.push(k);
        }
        *self = Self { mean, covariance };
        Ok(KalmanInnovation {
            residual,
            variance,
            gain,
        })
    }
}

/// Enforce the reduced component limit before using an input.
fn check(value: &Rational) -> Result<(), ConversionError> {
    let limit = RationalKalman::MAX_COMPONENT_BITS / 64;
    if value.numerator_limbs().len() > limit || value.denominator_limbs().len() > limit {
        return Err(ConversionError::Range);
    }
    Ok(())
}

/// Validate the shape before scanning any components.
fn check_slice(values: &[Rational], len: usize) -> Result<(), ConversionError> {
    if values.len() != len {
        return Err(ConversionError::Invalid);
    }
    values.iter().try_for_each(check)
}

/// Limit growth after each arithmetic operation.
fn bounded(value: Rational) -> Result<Rational, ConversionError> {
    check(&value)?;
    Ok(value)
}

/// Exact dot product of two validated equal-length rows.
fn dot(left: &[Rational], right: &[Rational]) -> Result<Rational, ConversionError> {
    left.iter()
        .zip(right)
        .try_fold(Rational::ZERO, |sum, (a, b)| bounded(sum + bounded(a * b)?))
}

/// Multiply a validated square matrix by a nonempty vector.
fn times_vector(
    matrix: &[Rational],
    vector: &[Rational],
) -> Result<Vec<Rational>, ConversionError> {
    matrix
        .chunks_exact(vector.len())
        .map(|row| dot(row, vector))
        .collect()
}

/// Append one row of a rank-one covariance downdate.
fn subtract_row(
    row: &[Rational],
    multiplier: &Rational,
    cross: &[Rational],
    result: &mut Vec<Rational>,
) -> Result<(), ConversionError> {
    for (a, b) in row.iter().zip(cross) {
        result.push(bounded(a - bounded(multiplier * b)?)?);
    }
    Ok(())
}

/// Check symmetry and positive semidefiniteness by Schur complements.
/// For a positive pivot p, completing the square gives a nonnegative
/// scalar term plus the quadratic form of C − vvᵀ/p. If p vanishes,
/// every adjacent vᵢ must vanish, since otherwise the associated
/// two-by-two principal minor would have determinant −vᵢ².
fn check_covariance(matrix: &[Rational], n: usize) -> Result<(), ConversionError> {
    check_slice(matrix, n * n)?;
    for (i, row) in matrix.chunks_exact(n).enumerate() {
        if row.iter().ne(matrix.iter().skip(i).step_by(n)) {
            return Err(ConversionError::Invalid);
        }
    }
    let mut remaining = matrix.to_vec();
    let mut next = Vec::with_capacity(n * n);
    for size in (1..=n).rev() {
        let (first, trailing) = remaining
            .split_at_checked(size)
            .ok_or(ConversionError::Invalid)?;
        let (pivot, cross) = first.split_first().ok_or(ConversionError::Invalid)?;
        if pivot < &Rational::ZERO {
            return Err(ConversionError::Invalid);
        }
        if pivot == &Rational::ZERO && cross.iter().any(|x| x != &Rational::ZERO) {
            return Err(ConversionError::Invalid);
        }
        next.clear();
        for (row, x) in trailing.chunks_exact(size).zip(cross) {
            let (_, rest) = row.split_first().ok_or(ConversionError::Invalid)?;
            if x == &Rational::ZERO {
                next.extend_from_slice(rest);
            } else {
                let multiplier = bounded(x.checked_div(pivot)?)?;
                subtract_row(rest, &multiplier, cross, &mut next)?;
            }
        }
        core::mem::swap(&mut remaining, &mut next);
    }
    Ok(())
}
