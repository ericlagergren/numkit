//! Implicit real double-shift QR on upper Hessenberg matrices.

use core::fmt;

use numkit::{Context, Decimal};

use crate::HessenbergError;

/// Failure of a real Schur decomposition.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SchurError {
    /// Shape, arithmetic, basis or resource failure, including a step
    /// or order limit outside the supported range.
    Hessenberg(HessenbergError),
    /// Tolerance must be finite and in [0, 1).
    InvalidTolerance,
    /// The iteration budget ended before reduction of a trailing block.
    NoConvergence {
        /// Number of complete steps.
        steps: usize,
        /// First row of the active block, zero based.
        start: usize,
        /// Exclusive upper row index of the active block.
        end: usize,
    },
    /// An irreducible pair lost its negative discriminant on rounding.
    UnresolvedPair {
        /// First row of the affected pair, zero based.
        start: usize,
    },
}

impl From<HessenbergError> for SchurError {
    fn from(error: HessenbergError) -> Self {
        Self::Hessenberg(error)
    }
}

impl fmt::Display for SchurError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Hessenberg(error) => error.fmt(f),
            Self::InvalidTolerance => f.write_str("Schur tolerance must be finite and in [0, 1)"),
            Self::NoConvergence { steps, start, end } => {
                write!(f, "active Schur block {start}..{end} after {steps} steps")
            }
            Self::UnresolvedPair { start } => {
                write!(f, "Schur pair at row {start} was lost on rounding")
            }
        }
    }
}

impl core::error::Error for SchurError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Hessenberg(error) => Some(error),
            _ => None,
        }
    }
}

/// Real Schur factors approximating A Q = Q T.
///
/// The returned T has real singletons and irreducible two-by-two
/// blocks. These indicate the spectrum of the approximation. The exact
/// residual does not certify individual eigenvalues of a general input.
#[derive(Debug, Clone)]
pub struct RealSchur<M> {
    /// Real block upper triangular matrix. A nonzero first subdiagonal
    /// entry marks a two-by-two block with negative discriminant.
    pub t: M,
    /// Approximately orthogonal change of basis. Columns are independent.
    pub q: M,
    /// Number of Francis sweeps and real pair reductions combined.
    pub steps: usize,
    /// Number of two-by-two blocks in T.
    pub complex_pairs: usize,
    /// Exact largest absolute entry of A Q − Q T.
    pub max_residual: Decimal,
    /// Exact largest absolute entry of QᵀQ − I.
    pub max_orthogonality_error: Decimal,
}

/// Real Schur decomposition of a general square decimal matrix.
pub trait DecimalSchur {
    /// Owned matrix in the input library.
    type Output;
    /// Reduce to Hessenberg form and perform implicit double-shift
    /// QR at 16 extra digits. Check both the local subdiagonal and
    /// the off-diagonal product against a relative tolerance before
    /// splitting. Classify isolated pairs by exact discriminant.
    /// Pass the final factors through the caller's context. Conditions
    /// accumulate with deferred traps.
    ///
    /// # Errors
    ///
    /// Order must be ≤16, `max_steps` ≤512 and tolerance finite
    /// in [0, 1). The precision, entry and arithmetic limits of
    /// [`crate::DecimalHessenberg`] apply, including to the tolerance.
    /// Also rejects exhausted budgets and unresolved rounded pairs.
    fn decimal_schur(
        &self,
        tolerance: &Decimal,
        max_steps: usize,
        cx: &mut Context,
    ) -> Result<RealSchur<Self::Output>, SchurError>;
}

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Decimal>> DecimalSchur for ndarray::ArrayBase<S, ndarray::Ix2> {
    type Output = ndarray::Array2<Decimal>;
    fn decimal_schur(
        &self,
        tolerance: &Decimal,
        max_steps: usize,
        cx: &mut Context,
    ) -> Result<RealSchur<Self::Output>, SchurError> {
        crate::qr::similarity::schur::compute(self.dim(), self, tolerance, max_steps, cx, |n, v| {
            ndarray::Array2::from_shape_vec((n, n), v).map_err(|_| HessenbergError::Limit)
        })
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Decimal, R, C>> DecimalSchur
    for nalgebra::Matrix<Decimal, R, C, S>
{
    type Output = nalgebra::DMatrix<Decimal>;
    fn decimal_schur(
        &self,
        tolerance: &Decimal,
        max_steps: usize,
        cx: &mut Context,
    ) -> Result<RealSchur<Self::Output>, SchurError> {
        crate::qr::similarity::schur::compute(
            self.shape(),
            self,
            tolerance,
            max_steps,
            cx,
            |n, v| Ok(nalgebra::DMatrix::from_row_iterator(n, n, v)),
        )
    }
}
