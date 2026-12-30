//! Root enclosures for a single nearby matrix using the real Schur factors.
use numkit::{Complex, Context, Decimal, Interval, Rational};

use crate::{DecimalSchur, RealSchur, SchurError};

/// Spectrum of one nearby matrix B = Q T Q⁻¹.
///
/// For the returned Schur factors, every eigenvalue of B is
/// enclosed, counting algebraic multiplicity. A is the original matrix.
/// The error bound measures the perturbation of the matrix. Individual
/// eigenvalues of A need not be close for highly nonnormal inputs.
#[derive(Debug, Clone)]
pub struct SchurSpectrum<M> {
    /// The decomposition used to form both diagnostics.
    pub schur: RealSchur<M>,
    /// One rectangle per eigenvalue of T in block order, with the
    /// positive imaginary part first in each conjugate pair.
    /// Real parts are exact. Imaginary parts are rounded outward.
    pub eigenvalues: Vec<Complex<Interval<Decimal>>>,
    /// Absolute, exact rational upper bound on ‖A − B‖²_F.
    pub backward_error_squared_upper: Rational,
}

/// Enclose the spectrum represented by a fresh Schur decomposition.
pub trait DecimalSpectrum: DecimalSchur {
    /// Run [`DecimalSchur::decimal_schur`] with the supplied arguments,
    /// then enclose the roots of the returned blocks and bound the
    /// squared Frobenius norm of the backward error.
    ///
    /// The rectangles are diagnostics. Exact components can exceed
    /// the caller's precision. Directed square roots use that precision
    /// with a wide exponent range independent of caller exponent limits.
    /// Conditions accumulate in `cx` with traps deferred.
    ///
    /// # Errors
    ///
    /// As for [`DecimalSchur::decimal_schur`]. Also rejects a failure
    /// to form or verify exact block or error bounds.
    fn decimal_spectrum(
        &self,
        tolerance: &Decimal,
        max_steps: usize,
        cx: &mut Context,
    ) -> Result<SchurSpectrum<Self::Output>, SchurError>;
}

#[cfg(feature = "ndarray")]
impl<S: ndarray::Data<Elem = Decimal>> DecimalSpectrum for ndarray::ArrayBase<S, ndarray::Ix2> {
    fn decimal_spectrum(
        &self,
        tolerance: &Decimal,
        max_steps: usize,
        cx: &mut Context,
    ) -> Result<SchurSpectrum<Self::Output>, SchurError> {
        let schur = self.decimal_schur(tolerance, max_steps, cx)?;
        crate::qr::similarity::schur::spectrum::extract(self.nrows(), schur, cx)
    }
}

#[cfg(feature = "nalgebra")]
impl<R: nalgebra::Dim, C: nalgebra::Dim, S: nalgebra::Storage<Decimal, R, C>> DecimalSpectrum
    for nalgebra::Matrix<Decimal, R, C, S>
{
    fn decimal_spectrum(
        &self,
        tolerance: &Decimal,
        max_steps: usize,
        cx: &mut Context,
    ) -> Result<SchurSpectrum<Self::Output>, SchurError> {
        let schur = self.decimal_schur(tolerance, max_steps, cx)?;
        crate::qr::similarity::schur::spectrum::extract(self.nrows(), schur, cx)
    }
}
