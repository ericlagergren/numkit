//! Exact normwise condition bounds for real and complex interval matrices.
use numkit::Rational;

use super::VerificationError;

/// Rational evidence bounding κ∞(A) = ‖A‖∞ ‖A⁻¹‖∞ for an entire matrix family.
///
/// Let M and E be the entrywise midpoint and radius, R = M⁻¹ and
/// q = ‖|R| E‖∞. Every admissible matrix satisfies ‖I − R A‖∞ ≤ q < 1.
/// In particular every inverse norm is between ‖R‖∞/(1+q) and
/// ‖R‖∞/(1−q). The condition number bounds also use κ∞ ≥ 1.
/// For a point matrix, both bounds equal its exact condition number.
///
/// For complex inputs these norms refer to the interleaved real matrix
/// described by [`VerifiedComplexCondition`].
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct ConditionCertificate {
    /// Lower bound on κ∞ for every admissible matrix.
    pub lower: Rational,
    /// Upper bound on κ∞ for every admissible matrix.
    pub upper: Rational,
    /// Largest row sum of minimum absolute entries.
    pub matrix_norm_lower: Rational,
    /// Largest row sum of maximum absolute entries.
    pub matrix_norm_upper: Rational,
    /// Exact ‖M⁻¹‖∞.
    pub midpoint_inverse_norm: Rational,
    /// Exact q = ‖|R| E‖∞, strictly less than one.
    pub defect: Rational,
}

/// Outcome of checking a uniform condition number bound.
#[derive(Debug, Clone, PartialEq, Eq)]
#[must_use]
pub enum ConditionVerification {
    /// All matrices are invertible and satisfy the enclosed bounds.
    Certified(Box<ConditionCertificate>),
    /// The midpoint is singular. Other members may be invertible.
    SingularMidpoint {
        /// First zero-based column without a pivot in the original matrix.
        column: usize,
    },
    /// The contraction test was inconclusive. No claim of singularity.
    Unresolved {
        /// Exact defect bound, at least one.
        defect: Rational,
    },
}

/// Bound the induced infinity-norm condition number of a real interval matrix.
pub trait VerifiedCondition {
    /// Use exact rational elimination and row sums. All entries of the
    /// input `Interval<Decimal>` matrix vary independently.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare and empty matrices.
    /// Arithmetic and workspace errors propagate. Singular midpoints and
    /// inconclusive contractions are [`ConditionVerification`] outcomes.
    fn verified_condition(&self) -> Result<ConditionVerification, VerificationError>;
}

/// Bound the condition number of a complex interval matrix in real coordinates.
///
/// Replace each entry a + ib by the block `[[a, −b], [b, a]]`.
/// The vector norm is the maximum absolute real or imaginary coordinate.
/// The induced matrix norm is the maximum row sum of |a| + |b|.
pub trait VerifiedComplexCondition {
    /// Certify all matrices in the supplied `Complex<Interval<Decimal>>`
    /// boxes. One exact real elimination serves all columns.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare matrices and orders outside 1 through 16.
    /// Endpoint and arithmetic limits match [`VerifiedCondition::verified_condition`].
    fn verified_complex_condition(&self) -> Result<ConditionVerification, VerificationError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod implementation {
    use numkit::{Decimal, Interval, Rational};

    use super::{
        ConditionCertificate, ConditionVerification, VerificationError, VerifiedComplexCondition,
        VerifiedCondition,
    };
    use crate::solve::{
        SolveError, elimination,
        verified::kernel::{BoxEntry, absolute, complex_entry, split},
    };

    type Entry = Interval<Decimal>;
    type Outcome = Result<ConditionVerification, VerificationError>;

    fn verify(
        shape: (usize, usize),
        stride: usize,
        entry: impl Fn(usize, usize) -> Result<(Rational, Rational), VerificationError>,
    ) -> Outcome {
        elimination::dimensions(shape, None).map_err(VerificationError::System)?;
        if shape.0 == 0 {
            return Err(VerificationError::Limit);
        }
        let n = stride
            .checked_mul(shape.0)
            .ok_or(VerificationError::Limit)?;
        let len = n.checked_mul(n).ok_or(VerificationError::Limit)?;
        let mut mid = Vec::new();
        mid.try_reserve_exact(len)
            .map_err(|_| VerificationError::Limit)?;
        let mut radii = Vec::new();
        radii
            .try_reserve_exact(n)
            .map_err(|_| VerificationError::Limit)?;
        let mut matrix_norm_lower = Rational::ZERO;
        let mut matrix_norm_upper = Rational::ZERO;
        for i in 0..n {
            let mut lo = Rational::ZERO;
            let mut hi = Rational::ZERO;
            let mut sum = Rational::ZERO;
            for j in 0..n {
                let (m, r) = entry(i, j)?;
                let a = absolute(&m);
                lo += (&a - &r).max(Rational::ZERO);
                hi += a + &r;
                sum += r;
                mid.push(m);
            }
            matrix_norm_lower = matrix_norm_lower.max(lo);
            matrix_norm_upper = matrix_norm_upper.max(hi);
            radii.push(sum);
        }
        let columns = match elimination::inverse(&mid, n) {
            Ok(columns) => columns,
            Err(SolveError::Singular { column }) => {
                return Ok(ConditionVerification::SingularMidpoint {
                    column: column / stride,
                });
            }
            Err(e) => return Err(VerificationError::System(e)),
        };
        // One pass through columns of R accumulates the row sums of
        // |R| and |R| E. Only the row sums of E are needed.
        let mut norms = vec![Rational::ZERO; n];
        let mut growth = vec![Rational::ZERO; n];
        for (column, radius) in columns.iter().zip(&radii) {
            for (i, x) in column.iter().enumerate() {
                let a = absolute(x);
                growth[i] += &a * radius;
                norms[i] += a;
            }
        }
        let defect = growth.into_iter().max().unwrap_or(Rational::ZERO);
        if defect >= Rational::ONE {
            return Ok(ConditionVerification::Unresolved { defect });
        }
        let midpoint_inverse_norm = norms.into_iter().max().unwrap_or(Rational::ZERO);
        let lower = (&matrix_norm_lower * &midpoint_inverse_norm)
            .checked_div(&(Rational::ONE + &defect))?
            .max(Rational::ONE);
        let upper = (&matrix_norm_upper * &midpoint_inverse_norm)
            .checked_div(&(Rational::ONE - &defect))?;
        Ok(ConditionVerification::Certified(Box::new(
            ConditionCertificate {
                lower,
                upper,
                matrix_norm_lower,
                matrix_norm_upper,
                midpoint_inverse_norm,
                defect,
            },
        )))
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = Entry>> VerifiedCondition for ndarray::ArrayBase<S, ndarray::Ix2> {
        fn verified_condition(&self) -> Outcome {
            verify(self.dim(), 1, |i, j| split(&self[(i, j)]))
        }
    }

    #[cfg(feature = "ndarray")]
    impl<S: ndarray::Data<Elem = BoxEntry>> VerifiedComplexCondition
        for ndarray::ArrayBase<S, ndarray::Ix2>
    {
        fn verified_complex_condition(&self) -> Outcome {
            verify(self.dim(), 2, |i, j| complex_entry(self, i, j))
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Entry, R, C>> VerifiedCondition
        for nalgebra::Matrix<Entry, R, C, S>
    {
        fn verified_condition(&self) -> Outcome {
            verify(self.shape(), 1, |i, j| split(&self[(i, j)]))
        }
    }

    #[cfg(feature = "nalgebra")]
    impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<BoxEntry, R, C>>
        VerifiedComplexCondition for nalgebra::Matrix<BoxEntry, R, C, S>
    {
        fn verified_complex_condition(&self) -> Outcome {
            verify(self.shape(), 2, |i, j| complex_entry(self, i, j))
        }
    }
}
