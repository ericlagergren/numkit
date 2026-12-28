//! Cyclic Jacobi rotations for small symmetric decimal matrices.

use core::fmt;

use numkit::{Context, Decimal, Status};

use crate::SolveError;

/// Failure to compute a symmetric eigendecomposition.
#[derive(Clone, Debug, PartialEq)]
pub enum EigenError {
    /// The matrix is rectangular.
    Shape(SolveError),
    /// Order, sweep budget, precision or arithmetic workspace limit exceeded.
    Limit,
    /// A matrix entry is infinite or NaN.
    NonFinite,
    /// The absolute stopping tolerance is negative or nonfinite.
    InvalidTolerance,
    /// A lower triangular entry differs from its transpose.
    NotSymmetric {
        /// Zero-based row index.
        row: usize,
        /// Zero-based column index.
        column: usize,
    },
    /// The sweep budget ran out before satisfying the stopping tolerance.
    NoConvergence {
        /// Completed sweeps.
        sweeps: usize,
        /// Largest remaining off-diagonal magnitude in the working matrix.
        max_off_diagonal: Decimal,
    },
    /// Overflow, underflow or a nonfinite result. Includes the conditions
    /// raised so far by this operation.
    Arithmetic(Status),
}

impl fmt::Display for EigenError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape(e) => e.fmt(f),
            Self::Limit => f.write_str("eigensolver size, precision or arithmetic limit exceeded"),
            Self::NonFinite => f.write_str("eigensolver requires finite matrix entries"),
            Self::InvalidTolerance => f.write_str("tolerance must be finite and nonnegative"),
            Self::NotSymmetric { row, column } => {
                write!(f, "asymmetric entry at ({row}, {column})")
            }
            Self::NoConvergence {
                sweeps,
                max_off_diagonal,
            } => write!(
                f,
                "largest off-diagonal magnitude is {max_off_diagonal} after {sweeps} sweeps"
            ),
            Self::Arithmetic(status) => write!(f, "eigensolver arithmetic failed with {status:?}"),
        }
    }
}

impl core::error::Error for EigenError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Shape(e) => Some(e),
            _ => None,
        }
    }
}

/// Approximate eigenpairs of a real symmetric matrix A.
///
/// Write D for the diagonal matrix of values and V for the returned
/// vectors. The two error diagnostics use A and the **returned** D and V
/// exactly. They can have more digits than the caller's precision.
#[derive(Clone, Debug)]
pub struct Eigenpairs<M> {
    /// Eigenvalues in nondecreasing order, including multiplicities.
    pub values: Vec<Decimal>,
    /// Owned matrix with the corresponding eigenvectors as columns.
    pub vectors: M,
    /// Number of complete passes over the upper triangle.
    pub sweeps: usize,
    /// Total number of plane rotations.
    pub rotations: usize,
    /// Largest remaining off-diagonal magnitude in the working matrix.
    pub max_off_diagonal: Decimal,
    /// Largest absolute entry of A V − V D.
    pub max_residual: Decimal,
    /// Largest absolute entry of Vᵀ V − I.
    pub max_orthogonality_error: Decimal,
}

/// Eigensolver for real symmetric matrices of [`Decimal`].
pub trait DecimalSymmetricEigen {
    /// Owned matrix in the input library.
    type Output;

    /// Apply cyclic Jacobi rotations until each off-diagonal magnitude is
    /// at most `tolerance`. Check initially and after each complete sweep.
    /// This absolute threshold applies to the working matrix. Inspect the
    /// returned diagnostics separately for the accuracy of the eigenpairs.
    ///
    /// Rotations use 12 extra digits and nearest-even rounding. Round each
    /// eigenvalue and vector component in the caller's context. Status is
    /// sticky across working and final arithmetic. Traps remain deferred.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare, asymmetric or nonfinite matrices, negative or
    /// nonfinite tolerance, order above 16, budget above 64 sweeps, precision
    /// above 512 and nonzero inputs exceeding 512 digits or absolute adjusted
    /// exponent 512. Also checks workspace limits, arithmetic errors and
    /// exhaustion of the supplied sweep budget.
    fn decimal_symmetric_eigen(
        &self,
        tolerance: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<Eigenpairs<Self::Output>, EigenError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel;

pub(crate) mod verified;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2};

    use super::{Context, Decimal, DecimalSymmetricEigen, EigenError, Eigenpairs, kernel};

    impl<S: Data<Elem = Decimal>> DecimalSymmetricEigen for ArrayBase<S, Ix2> {
        type Output = Array2<Decimal>;

        fn decimal_symmetric_eigen(
            &self,
            tolerance: &Decimal,
            max_sweeps: usize,
            cx: &mut Context,
        ) -> Result<Eigenpairs<Self::Output>, EigenError> {
            kernel::compute(self.dim(), self, tolerance, max_sweeps, cx, |v| {
                Array2::from_shape_vec(self.dim(), v).map_err(|_| EigenError::Limit)
            })
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};

    use super::{Context, Decimal, DecimalSymmetricEigen, EigenError, Eigenpairs, kernel};

    impl<R: Dim, C: Dim, S: Storage<Decimal, R, C>> DecimalSymmetricEigen for Matrix<Decimal, R, C, S> {
        type Output = DMatrix<Decimal>;

        fn decimal_symmetric_eigen(
            &self,
            tolerance: &Decimal,
            max_sweeps: usize,
            cx: &mut Context,
        ) -> Result<Eigenpairs<Self::Output>, EigenError> {
            kernel::compute(self.shape(), self, tolerance, max_sweeps, cx, |v| {
                Ok(DMatrix::from_row_iterator(self.nrows(), self.ncols(), v))
            })
        }
    }
}
