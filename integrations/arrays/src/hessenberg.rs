//! Upper Hessenberg reduction for square decimal matrices.
use core::fmt;

use numkit::{Context, Decimal, Status};

/// Failure of the orthogonal similarity reduction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum HessenbergError {
    /// A similarity reduction requires a square matrix.
    NonSquare {
        /// Number of input rows.
        rows: usize,
        /// Number of input columns.
        columns: usize,
    },
    /// Order, precision or arithmetic workspace limit exceeded.
    Limit,
    /// A matrix entry was infinite or NaN.
    NonFinite,
    /// Overflow, underflow or a nonfinite arithmetic result.
    Arithmetic(Status),
    /// The rounded Q did not meet the sufficient test for independence.
    UnresolvedBasis,
}

impl fmt::Display for HessenbergError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonSquare { rows, columns } => {
                write!(f, "expected a square matrix, got {rows} × {columns}")
            }
            Self::Limit => f.write_str("Hessenberg order, precision or arithmetic limit exceeded"),
            Self::NonFinite => f.write_str("Hessenberg reduction requires finite entries"),
            Self::Arithmetic(status) => write!(f, "Hessenberg arithmetic failed with {status:?}"),
            Self::UnresolvedBasis => f.write_str("could not certify independent basis columns"),
        }
    }
}

impl core::error::Error for HessenbergError {}

/// Approximate similarity A Q ≈ Q H.
///
/// The square matrix Q has independent columns. They are approximately
/// orthonormal. Both absolute errors are exact for the returned values
/// and can contain more digits than the requested precision.
#[derive(Debug, Clone)]
pub struct Hessenberg<M> {
    /// Upper Hessenberg matrix with exact zeros below the first subdiagonal.
    pub h: M,
    /// Change of basis, with n max|QᵀQ − I| < 1 for order n.
    pub q: M,
    /// Number of Householder reflections applied.
    pub reflections: usize,
    /// Largest absolute entry of A Q − Q H.
    pub max_residual: Decimal,
    /// Largest absolute entry of Qᵀ Q − I.
    pub max_orthogonality_error: Decimal,
}

/// Upper Hessenberg form of a general square matrix of [`Decimal`] entries.
pub trait DecimalHessenberg {
    /// Owned matrix in the input library.
    type Output;

    /// Apply two-sided Householder reflections with 16 extra digits,
    /// nearest-even rounding and wide exponent bounds. Skip columns
    /// already zero below the first subdiagonal. Round both factors in
    /// the caller's context, collecting conditions with deferred traps.
    ///
    /// # Errors
    ///
    /// Requires finite square input of order ≤32, precision ≤512 and
    /// nonzero entries of ≤512 digits and absolute adjusted exponent
    /// ≤512. Rejects excessive intermediate exponents and dot spans,
    /// overflow, underflow and inconclusive basis independence checks.
    fn decimal_hessenberg(
        &self,
        cx: &mut Context,
    ) -> Result<Hessenberg<Self::Output>, HessenbergError>;
}

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Decimal>> DecimalHessenberg for ndarray::ArrayBase<S, ndarray::Ix2> {
    type Output = ndarray::Array2<Decimal>;
    fn decimal_hessenberg(
        &self,
        cx: &mut Context,
    ) -> Result<Hessenberg<Self::Output>, HessenbergError> {
        crate::qr::similarity::compute(self.dim(), self, cx, |n, v| {
            ndarray::Array2::from_shape_vec((n, n), v).map_err(|_| HessenbergError::Limit)
        })
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Decimal, R, C>> DecimalHessenberg
    for nalgebra::Matrix<Decimal, R, C, S>
{
    type Output = nalgebra::DMatrix<Decimal>;
    fn decimal_hessenberg(
        &self,
        cx: &mut Context,
    ) -> Result<Hessenberg<Self::Output>, HessenbergError> {
        crate::qr::similarity::compute(self.shape(), self, cx, |n, v| {
            Ok(nalgebra::DMatrix::from_row_iterator(n, n, v))
        })
    }
}
