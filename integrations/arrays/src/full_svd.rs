//! Complete bases for the compact decimal Jacobi SVD.

use core::fmt;

use numkit::{Context, Decimal};

use crate::{DecimalSvd, SvdError};

/// Failure to compute and certify the two returned bases.
#[derive(Debug, Clone, PartialEq)]
pub enum FullSvdError {
    /// Input, convergence or arithmetic failure in the decomposition
    /// or the completion.
    Svd(SvdError),
    /// A direction vanished or the exact orthogonality error was too
    /// large to certify independence. Try higher precision or a tighter
    /// correlation tolerance.
    UnresolvedBasis,
}

impl From<SvdError> for FullSvdError {
    fn from(error: SvdError) -> Self {
        Self::Svd(error)
    }
}

impl fmt::Display for FullSvdError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Svd(error) => error.fmt(f),
            Self::UnresolvedBasis => f.write_str("could not certify independent SVD columns"),
        }
    }
}

impl core::error::Error for FullSvdError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Svd(error) => Some(error),
            Self::UnresolvedBasis => None,
        }
    }
}

/// Approximate A = U Σ Vᵀ with complete, independently checked bases.
///
/// For m × n input the first `retained` columns and singular values
/// come directly from [`DecimalSvd`]. Further columns complete the
/// bases, including when the cutoff discarded small nonzero values.
/// They need not lie in the exact null spaces. Each returned basis Q
/// of order d satisfies d max |QᵀQ − I| < 1 (entrywise maximum).
#[derive(Debug, Clone)]
pub struct FullSvd<M> {
    /// Left basis of shape m × m.
    pub u: M,
    /// Diagonal of the rectangular Σ, padded with zeros to min(m, n).
    pub singular_values: Vec<Decimal>,
    /// Right basis of shape n × n.
    pub v: M,
    /// Number of retained values before padding. This depends on the
    /// cutoff and working precision.
    pub retained: usize,
    /// Completed sweeps.
    pub sweeps: usize,
    /// Total number of plane rotations.
    pub rotations: usize,
    /// Largest remaining absolute correlation at working precision.
    pub max_correlation: Decimal,
    /// Exact largest absolute entry of A − U Σ Vᵀ.
    pub max_residual: Decimal,
    /// Exact largest absolute entry of UᵀU − I on the full basis.
    pub max_u_orthogonality_error: Decimal,
    /// Exact largest absolute entry of VᵀV − I on the full basis.
    pub max_v_orthogonality_error: Decimal,
}

/// One-sided Jacobi SVD with complete bases.
pub trait DecimalFullSvd: DecimalSvd {
    /// Compute [`DecimalSvd::decimal_svd`] with the given parameters,
    /// preserving its returned entries. Extend the bases by projecting
    /// coordinate vectors against the existing directions with two
    /// passes of modified Gram-Schmidt. Work at 16 extra digits and
    /// round added columns in the caller's context. The context collects
    /// all arithmetic conditions with deferred traps.
    ///
    /// # Errors
    ///
    /// The limits and errors of [`DecimalSvd::decimal_svd`] apply.
    /// Returns [`FullSvdError::UnresolvedBasis`] if either completed
    /// basis fails the independence check or a direction vanishes.
    fn decimal_full_svd(
        &self,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<FullSvd<Self::Output>, FullSvdError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
fn complete<M: core::ops::Index<(usize, usize), Output = Decimal>>(
    (m, n): (usize, usize),
    compact: crate::Svd<M>,
    cx: &mut Context,
    wrap: impl Fn(usize, Vec<Decimal>) -> Result<M, SvdError>,
) -> Result<FullSvd<M>, FullSvdError> {
    let mut singular_values = compact.singular_values;
    let retained = singular_values.len();
    singular_values.resize(m.min(n), Decimal::ZERO);
    let (u, max_u_orthogonality_error) = crate::svd::extend(m, retained, &compact.u, cx)?;
    let (v, max_v_orthogonality_error) = crate::svd::extend(n, retained, &compact.v, cx)?;
    Ok(FullSvd {
        u: wrap(m, u)?,
        singular_values,
        v: wrap(n, v)?,
        retained,
        sweeps: compact.sweeps,
        rotations: compact.rotations,
        max_correlation: compact.max_correlation,
        // Every extra column is multiplied by zero. The retained
        // factors and hence the exact reconstruction error are unchanged.
        max_residual: compact.max_residual,
        max_u_orthogonality_error,
        max_v_orthogonality_error,
    })
}

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Decimal>> DecimalFullSvd for ndarray::ArrayBase<S, ndarray::Ix2> {
    fn decimal_full_svd(
        &self,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<FullSvd<Self::Output>, FullSvdError> {
        let compact = self.decimal_svd(tolerance, cutoff, max_sweeps, cx)?;
        complete(self.dim(), compact, cx, |d, x| {
            ndarray::Array2::from_shape_vec((d, d), x).map_err(|_| SvdError::Limit)
        })
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Decimal, R, C>> DecimalFullSvd
    for nalgebra::Matrix<Decimal, R, C, S>
{
    fn decimal_full_svd(
        &self,
        tolerance: &Decimal,
        cutoff: &Decimal,
        max_sweeps: usize,
        cx: &mut Context,
    ) -> Result<FullSvd<Self::Output>, FullSvdError> {
        let compact = self.decimal_svd(tolerance, cutoff, max_sweeps, cx)?;
        complete(self.shape(), compact, cx, |d, x| {
            Ok(nalgebra::DMatrix::from_row_iterator(d, d, x))
        })
    }
}
