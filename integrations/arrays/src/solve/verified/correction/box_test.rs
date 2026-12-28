//! Strict inclusion for a supplied error box.
use core::fmt;

use numkit::{Decimal, Rational};

use super::{CorrectionError, CorrectionEvidence};

/// Evidence for the test z + B X < X on a supplied positive vector X.
///
/// All inequalities are strict coordinate by coordinate. Complex systems
/// interleave real and imaginary components in logical row order.
#[derive(Debug, Clone, PartialEq)]
#[must_use]
pub struct CorrectionBox<V> {
    /// Outward enclosures of y ± (z + B X) when the test succeeds.
    /// `None` means invertibility and the error remain undecided.
    pub bounds: Option<V>,
    /// The supplied positive vector X as exact rationals.
    pub test_radii: Vec<Rational>,
    /// The exact vector z + B X, including on an unsuccessful test.
    pub image_radii: Vec<Rational>,
    /// Comparison matrix B and preconditioned residual bound z.
    pub evidence: CorrectionEvidence,
}

/// Malformed test box or an error in the underlying correction.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum CorrectionBoxError {
    /// The number of supplied radii differs from the number of real axes.
    Length {
        /// Number of real axes.
        expected: usize,
        /// Supplied radius count.
        actual: usize,
    },
    /// Index of a nonpositive or nonfinite radius, starting at zero.
    InvalidRadius(usize),
    /// System validation, numeric limits or arithmetic prevented the test.
    Correction(CorrectionError),
}

impl From<CorrectionError> for CorrectionBoxError {
    fn from(error: CorrectionError) -> Self {
        Self::Correction(error)
    }
}

impl fmt::Display for CorrectionBoxError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Length { expected, actual } => {
                write!(f, "expected {expected} component radii, got {actual}")
            }
            Self::InvalidRadius(i) => write!(f, "component radius {i} must be finite and positive"),
            Self::Correction(e) => e.fmt(f),
        }
    }
}

impl core::error::Error for CorrectionBoxError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Correction(e) => Some(e),
            _ => None,
        }
    }
}

/// Test a real error box around a supplied approximation.
pub trait VerifiedCorrectionBox<Rhs, Preconditioner, Approximation> {
    /// Owned vector of solution intervals.
    type Output;

    /// Check z + B X < X with the same exact z, B as
    /// [`crate::VerifiedCorrection`] and one positive test radius per
    /// coordinate. This can certify a solution even when a comparison
    /// row sums to one or more. The test for an empty system succeeds.
    ///
    /// # Errors
    ///
    /// Radii must be finite and positive and obey the point limits of
    /// [`crate::VerifiedCorrection::verified_correction`]. That method's
    /// system, precision and arithmetic errors also propagate.
    fn verified_correction_box(
        &self,
        rhs: &Rhs,
        preconditioner: &Preconditioner,
        approximation: &Approximation,
        radii: &[Decimal],
        precision: usize,
    ) -> Result<CorrectionBox<Self::Output>, CorrectionBoxError>;
}

/// Test a complex error box around a supplied approximation.
pub trait VerifiedComplexCorrectionBox<Rhs, Preconditioner, Approximation> {
    /// Owned vector of complex solution rectangles.
    type Output;

    /// Check z + B X < X with the direct residual bounds of
    /// [`crate::VerifiedComplexCorrection`]. Supply two positive radii
    /// per coordinate, real part then imaginary part. The test for an
    /// empty system succeeds.
    ///
    /// # Errors
    ///
    /// Radii must be finite and positive and obey the point limits of
    /// [`crate::VerifiedComplexCorrection::verified_complex_correction`].
    /// That method's system, precision and arithmetic errors also propagate.
    fn verified_complex_correction_box(
        &self,
        rhs: &Rhs,
        preconditioner: &Preconditioner,
        approximation: &Approximation,
        radii: &[Decimal],
        precision: usize,
    ) -> Result<CorrectionBox<Self::Output>, CorrectionBoxError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
pub(super) fn check<V>(
    system: super::kernel::Prepared,
    radii: &[Decimal],
    output: impl FnOnce(Vec<numkit::Interval<Decimal>>) -> V,
) -> Result<CorrectionBox<V>, CorrectionBoxError> {
    use super::kernel::{bounds, point};
    let n = system.y.len();
    if radii.len() != n {
        return Err(CorrectionBoxError::Length {
            expected: n,
            actual: radii.len(),
        });
    }
    let mut test_radii = Vec::with_capacity(n);
    for (i, x) in radii.iter().enumerate() {
        if !x.is_finite() || x.is_sign_negative() || x.is_zero() {
            return Err(CorrectionBoxError::InvalidRadius(i));
        }
        test_radii.push(point(x).map_err(CorrectionError::from)?);
    }
    let evidence = system.evidence;
    let mut image_radii = Vec::with_capacity(n);
    for (z, row) in evidence.residual.iter().zip(&evidence.comparison) {
        let mut image = z.clone();
        for (a, r) in row.iter().zip(&test_radii) {
            image += a * r;
        }
        image_radii.push(image);
    }
    // Strict inclusion gives a contraction in the norm max |e_i|/X_i.
    // Its fixed point lies in the image of the original box.
    let strict = image_radii.iter().zip(&test_radii).all(|(g, x)| g < x);
    let bounds = if strict {
        Some(output(
            bounds(system.cx, &system.y, image_radii.iter().cloned())
                .map_err(CorrectionError::from)?,
        ))
    } else {
        None
    };
    Ok(CorrectionBox {
        bounds,
        test_radii,
        image_radii,
        evidence,
    })
}
