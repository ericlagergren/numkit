//! Real Cholesky factors for symmetric positive definite decimal matrices.

use core::fmt;

use numkit::{Context, Status};

use crate::SolveError;

pub(crate) mod verified;

/// Failure to build a Cholesky factor or solve with it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum CholeskyError {
    /// The matrix is rectangular or the right-hand side has the wrong length.
    Shape(SolveError),
    /// Matrix order, precision or an arithmetic workspace limit was exceeded.
    Limit,
    /// A matrix or right-hand side entry is infinite or NaN.
    NonFinite,
    /// The two triangles disagree or a Hermitian diagonal is nonreal.
    NotSymmetric {
        /// Zero-based row on or below the diagonal.
        row: usize,
        /// Corresponding zero-based column.
        column: usize,
    },
    /// Exact elimination produced a nonpositive pivot.
    NotPositiveDefinite {
        /// First offending zero-based column.
        column: usize,
    },
    /// The context could not represent an intermediate or result.
    /// Carries the conditions raised so far by this operation.
    Arithmetic(Status),
}

impl fmt::Display for CholeskyError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape(e) => e.fmt(f),
            Self::Limit => f.write_str("Cholesky size, precision or arithmetic limit exceeded"),
            Self::NonFinite => f.write_str("Cholesky requires finite operands"),
            Self::NotSymmetric { row, column } => {
                write!(f, "asymmetric entry at ({row}, {column})")
            }
            Self::NotPositiveDefinite { column } => {
                write!(f, "nonpositive pivot at column {column}")
            }
            Self::Arithmetic(status) => write!(f, "Cholesky arithmetic failed with {status:?}"),
        }
    }
}

impl core::error::Error for CholeskyError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Shape(e) => Some(e),
            _ => None,
        }
    }
}

/// An owned lower triangular factor approximating A = L Lᵀ.
///
/// Reuse it to solve several systems. Solutions use the stored, rounded
/// entries and are approximate even when the input was exact.
#[derive(Clone, Debug)]
pub struct Cholesky<M> {
    lower: M,
}

impl<M> Cholesky<M> {
    /// Borrow the lower triangular matrix L with zeros above the diagonal.
    pub fn lower(&self) -> &M {
        &self.lower
    }
}

/// Cholesky decomposition of a square matrix of `numkit::Decimal`.
pub trait DecimalCholesky {
    /// Owned lower matrix in the input library.
    type Output;

    /// Check symmetry and positive definiteness exactly, then form L using
    /// the caller's precision, rounding mode and exponent limits.
    /// The empty square matrix yields an empty factor.
    ///
    /// # Errors
    ///
    /// Rejects shape errors, nonfinite entries, unequal triangles and
    /// nonpositive pivots. Limits are order 32, context precision 1024,
    /// input precision 1024, absolute adjusted exponent 1024 for nonzero
    /// entries and 8192 bits per stored rational component. Overflow and
    /// underflow return [`CholeskyError::Arithmetic`]. The context keeps
    /// newly raised flags and its original flags, with traps deferred.
    fn decimal_cholesky(&self, cx: &mut Context) -> Result<Cholesky<Self::Output>, CholeskyError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, ArrayBase, Data, Ix1, Ix2};
    use numkit::Decimal;

    use super::{Cholesky, CholeskyError, Context, DecimalCholesky, kernel};

    impl<S: Data<Elem = Decimal>> DecimalCholesky for ArrayBase<S, Ix2> {
        type Output = Array2<Decimal>;

        fn decimal_cholesky(
            &self,
            cx: &mut Context,
        ) -> Result<Cholesky<Self::Output>, CholeskyError> {
            let entries = kernel::factor(self.dim(), self, cx)?;
            let lower =
                Array2::from_shape_vec(self.dim(), entries).map_err(|_| CholeskyError::Limit)?;
            Ok(Cholesky { lower })
        }
    }

    impl Cholesky<Array2<Decimal>> {
        /// Solve L Lᵀ x = b by forward and backward substitution.
        ///
        /// # Errors
        ///
        /// Rejects a length mismatch, a nonfinite right-hand side, limits
        /// as for [`DecimalCholesky`], underflow and overflow.
        pub fn solve<S: Data<Elem = Decimal>>(
            &self,
            rhs: &ArrayBase<S, Ix1>,
            cx: &mut Context,
        ) -> Result<Array1<Decimal>, CholeskyError> {
            kernel::solve(self.lower.nrows(), &self.lower, rhs.iter(), cx).map(Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::Decimal;

    use super::{Cholesky, CholeskyError, Context, DecimalCholesky, kernel};

    impl<R: Dim, C: Dim, S: Storage<Decimal, R, C>> DecimalCholesky for Matrix<Decimal, R, C, S> {
        type Output = DMatrix<Decimal>;

        fn decimal_cholesky(
            &self,
            cx: &mut Context,
        ) -> Result<Cholesky<Self::Output>, CholeskyError> {
            let entries = kernel::factor(self.shape(), self, cx)?;
            let lower = DMatrix::from_row_iterator(self.nrows(), self.ncols(), entries);
            Ok(Cholesky { lower })
        }
    }

    impl Cholesky<DMatrix<Decimal>> {
        /// Solve L Lᵀ x = b by forward and backward substitution.
        ///
        /// # Errors
        ///
        /// Rejects a length mismatch, a nonfinite right-hand side, limits
        /// as for [`DecimalCholesky`], underflow and overflow.
        pub fn solve<N: Dim, S: Storage<Decimal, N, U1>>(
            &self,
            rhs: &Vector<Decimal, N, S>,
            cx: &mut Context,
        ) -> Result<DVector<Decimal>, CholeskyError> {
            kernel::solve(self.lower.nrows(), &self.lower, rhs.iter(), cx).map(DVector::from_vec)
        }
    }
}
