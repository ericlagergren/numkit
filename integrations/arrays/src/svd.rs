//! Compact singular value decomposition of small decimal matrices.

use core::fmt;

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
pub(crate) use kernel::completion::extend;
use numkit::{Context, Decimal, Status};

/// Failure to compute a decimal singular value decomposition.
#[derive(Debug, Clone, PartialEq)]
pub enum SvdError {
    /// A dimension, precision, sweep or arithmetic workspace limit was exceeded.
    Limit,
    /// A matrix entry is infinite or NaN.
    NonFinite,
    /// The dimensionless correlation tolerance is outside `[0, 1)` or nonfinite.
    InvalidTolerance,
    /// The absolute column cutoff is negative or nonfinite.
    InvalidCutoff,
    /// The sweep budget ran out with correlated columns remaining.
    NoConvergence {
        /// Number of complete sweeps.
        sweeps: usize,
        /// Largest absolute normalized dot product of active columns.
        max_correlation: Decimal,
    },
    /// Overflow, underflow or a nonfinite result. Carries the conditions
    /// raised so far by this operation.
    Arithmetic(Status),
}

impl fmt::Display for SvdError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Limit => f.write_str("SVD size, precision or arithmetic limit exceeded"),
            Self::NonFinite => f.write_str("SVD requires finite matrix entries"),
            Self::InvalidTolerance => f.write_str("SVD tolerance must be finite and in [0, 1)"),
            Self::InvalidCutoff => f.write_str("SVD cutoff must be finite and nonnegative"),
            Self::NoConvergence {
                sweeps,
                max_correlation,
            } => write!(
                f,
                "maximum column correlation is {max_correlation} after {sweeps} sweeps"
            ),
            Self::Arithmetic(status) => write!(f, "SVD arithmetic failed with {status:?}"),
        }
    }
}

impl core::error::Error for SvdError {}

/// Compact factors approximating A = U diag(σ) Vᵀ.
///
/// If the input is m × n and r values are retained, U is m × r and V is
/// n × r. The three exact errors use the returned factors and can
/// contain more digits than the caller's precision.
#[derive(Debug, Clone)]
pub struct Svd<M> {
    /// Left singular vectors as columns.
    pub u: M,
    /// Retained singular values σ in nonincreasing order.
    pub singular_values: Vec<Decimal>,
    /// Right singular vectors as columns.
    pub v: M,
    /// Completed sweeps.
    pub sweeps: usize,
    /// Total number of plane rotations.
    pub rotations: usize,
    /// Largest remaining absolute correlation at working precision.
    pub max_correlation: Decimal,
    /// Exact largest absolute entry of A − U diag(σ) Vᵀ.
    pub max_residual: Decimal,
    /// Exact largest absolute entry of Uᵀ U − I.
    pub max_u_orthogonality_error: Decimal,
    /// Exact largest absolute entry of Vᵀ V − I.
    pub max_v_orthogonality_error: Decimal,
}

/// Direct one-sided Jacobi SVD of a rectangular matrix of [`Decimal`].
pub trait DecimalSvd {
    /// Owned matrix in the input library.
    type Output;

    /// Rotate pairs of columns until their absolute normalized dot
    /// products are at most `tolerance`. Work on the transpose for wide
    /// inputs. Skip and omit columns with a working norm at or below
    /// `cutoff`. This absolute threshold affects the approximation and
    /// does not determine exact rank. Inspect the reconstruction error.
    ///
    /// Sweeps use nearest-even rounding with 16 extra digits. The caller's
    /// context rounds the returned values and vectors and accumulates all
    /// arithmetic conditions. Traps remain deferred.
    ///
    /// # Errors
    ///
    /// Requires finite entries, a tolerance in `[0, 1)`, and a finite
    /// nonnegative cutoff. Dimensions are limited to 16, sweeps to 64,
    /// precision to 512, and nonzero inputs to 512 digits and absolute
    /// adjusted exponent 512. Also checks workspace limits, exhaustion of
    /// the sweep budget, overflow and underflow.
    fn decimal_svd(
        &self,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<Svd<Self::Output>, SvdError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel;

pub(crate) mod verified;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2};

    use super::{Context, Decimal, DecimalSvd, Svd, SvdError, kernel};

    impl<S: Data<Elem = Decimal>> DecimalSvd for ArrayBase<S, Ix2> {
        type Output = Array2<Decimal>;

        fn decimal_svd(
            &self,
            tolerance: &Decimal,
            cutoff: &Decimal,
            max_sweeps: usize,
            cx: &mut Context,
        ) -> Result<Svd<Self::Output>, SvdError> {
            kernel::compute(
                self.dim(),
                self,
                tolerance,
                cutoff,
                max_sweeps,
                cx,
                |m, n, x| Array2::from_shape_vec((m, n), x).map_err(|_| SvdError::Limit),
            )
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};

    use super::{Context, Decimal, DecimalSvd, Svd, SvdError, kernel};

    impl<R: Dim, C: Dim, S: Storage<Decimal, R, C>> DecimalSvd for Matrix<Decimal, R, C, S> {
        type Output = DMatrix<Decimal>;

        fn decimal_svd(
            &self,
            tolerance: &Decimal,
            cutoff: &Decimal,
            max_sweeps: usize,
            cx: &mut Context,
        ) -> Result<Svd<Self::Output>, SvdError> {
            kernel::compute(
                self.shape(),
                self,
                tolerance,
                cutoff,
                max_sweeps,
                cx,
                |m, n, x| Ok(DMatrix::from_row_iterator(m, n, x)),
            )
        }
    }
}
