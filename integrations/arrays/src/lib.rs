#![doc = include_str!("../README.md")]

use core::fmt;

pub use cholesky::verified::{CholeskyVerification, VerifiedCholesky, VerifiedComplexCholesky};
use numkit::{ConversionError, DecimalArithmetic, Rational};

mod cholesky;
pub use cholesky::{Cholesky, CholeskyError, DecimalCholesky};
pub use inertia::hermitian::VerifiedHermitianInertia;

mod inertia;
pub use inertia::{
    InertiaBounds, InertiaError, SingularCountBounds, SingularCountError, VerifiedInertia,
    VerifiedSingularCounts,
};

mod dot;
pub use dot::{DotElement, GemmElement};

mod rank;
pub use rank::{ExactRankFactorization, RankFactorization};

mod lu;
pub use lu::{DecimalBlockedLu, DecimalLu, Lu, LuError};

mod pseudoinverse;
pub use pseudoinverse::{ExactMinimumNorm, ExactPseudoinverse, MinimumNormFit, Pseudoinverse};

/// Failure before a complete result was available.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum Error {
    /// Incompatible dimensions or a result too large to represent.
    Shape {
        /// Extent of each axis of the left input.
        left: Vec<usize>,
        /// Extent of each axis of the right input.
        right: Vec<usize>,
    },
    /// The first failed scalar operation, accumulator update or finalization.
    Element {
        /// Zero-based offset in logical iteration order, independent of
        /// storage strides. Row-major for ndarray, column-major for nalgebra and faer.
        index: usize,
        /// Underlying scalar failure.
        source: ConversionError,
    },
}

mod full_svd;
pub use full_svd::{DecimalFullSvd, FullSvd, FullSvdError};

mod svd;
pub use svd::{
    DecimalSvd, Svd, SvdError,
    verified::{SingularValueBounds, VerifiedSingularValues},
};

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod spectral;

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Shape { left, right } => write!(f, "shape mismatch {left:?} and {right:?}"),
            Self::Element { index, source } => write!(f, "{source} at element {index}"),
        }
    }
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod optimization;

mod linear_program;
pub use linear_program::{ExactLinearProgram, LinearProgram, LpCertificate, LpError};

mod quadratic_program;
pub use quadratic_program::{ExactQuadraticProgram, QpCertificate, QpError, QuadraticProgram};

mod complex_product;
pub use complex_product::{ComplexBoxDot, VerifiedComplexMatMul};

impl core::error::Error for Error {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Shape { .. } => None,
            Self::Element { source, .. } => Some(source),
        }
    }
}

mod hessenberg;
pub use hessenberg::{DecimalHessenberg, Hessenberg, HessenbergError};

mod schur;
pub use schur::{DecimalSchur, RealSchur, SchurError};

mod spectrum;
pub use spectrum::{DecimalSpectrum, SchurSpectrum};

mod qr;
pub use qr::{DecimalQr, Qr, QrError};

mod sparse;
pub use sparse::{
    CgReport, CgStop, CscMatrix, CsrMatrix, DEFAULT_SPARSE_BYTES, GmresReport, GmresStop,
    LanczosReport, LanczosStop, RitzEstimate, SparseError, SparseSolveError,
};
#[doc(inline)]
pub use sparse::{DecimalCgReport, DecimalCgStop};

/// Scaled matrix products with one user-selected finalization per entry.
pub trait CheckedGemm<Rhs, Addend, U> {
    /// An owned matrix with output scalar `U`.
    type Output;

    /// Evaluate `alpha * (self * rhs) + beta * c` as exact ratios. The
    /// closure selects the destination format and rounding once per entry.
    /// All three inputs can share storage. Each component is read even
    /// when its multiplier is zero, so nonfinite values remain errors.
    /// The result is row-major for ndarray and column-major for nalgebra.
    /// A zero inner dimension gives `beta * c`. An empty result makes no calls.
    ///
    /// # Errors
    ///
    /// Both matrix shapes and output capacity are checked before arithmetic.
    /// [`Error::Element`] reports the first output index with an input,
    /// accumulator or finalization error. Finalizer side effects remain,
    /// but callers never receive a partial matrix.
    fn checked_gemm(
        &self,
        alpha: &Rational,
        rhs: &Rhs,
        beta: &Rational,
        c: &Addend,
        finish: impl FnMut(Rational) -> Result<U, ConversionError>,
    ) -> Result<Self::Output, Error>;
}

mod eigen;
pub use eigen::{
    DecimalSymmetricEigen, EigenError, Eigenpairs,
    verified::{EigenvalueVerification, VerifiedSymmetricEigenvalues},
};

mod gershgorin;
pub use gershgorin::{
    GershgorinCover, GershgorinRegion, VerifiedGershgorin, VerifiedWeightedGershgorin,
    WeightedGershgorinError,
};

/// Matrix multiplication with an exact dot product at each output coordinate.
///
/// Implemented for two-dimensional ndarray arrays, nalgebra and faer matrices,
/// including strided views. The output element type `U` is selected by the
/// finalizer, so its precision, scale and even representation can differ
/// from the inputs.
pub trait CheckedMatMul<Rhs, U> {
    /// Input scalar shared by both matrices.
    type Item: DotElement;
    /// Owned two-dimensional result with elements of type `U`.
    type Output;

    /// Multiply an m × k matrix by a k × n matrix. Invoke `finish` once
    /// per entry with the exact sum of its k products, in logical output
    /// order. For k = 0 each call receives an empty accumulator.
    ///
    /// # Errors
    ///
    /// Shape and output capacity checks precede arithmetic. On accumulator
    /// or finalizer failure, [`Error::Element`] identifies the output entry.
    /// No partial matrix is returned. Earlier finalizer side effects remain.
    fn checked_matmul(
        &self,
        rhs: &Rhs,
        finish: impl FnMut(<Self::Item as DotElement>::Accumulator) -> Result<U, ConversionError>,
    ) -> Result<Self::Output, Error>;
}

#[doc(inline)]
pub use solve::fit::{
    ExactRidge, ExactRidgeDiagnostics, RidgeDiagnostics, RidgeError, RidgeFit, RidgeRow,
};
pub use solve::{
    component::{
        ComponentCertificate, ComponentInverseVerification, ComponentVerification,
        VerifiedComplexComponentInverse, VerifiedComplexComponentSolve, VerifiedComponentInverse,
        VerifiedComponentSolve,
    },
    fit::{ExactLeastSquares, FitError, LeastSquaresFit},
    least_squares::{
        LeastSquaresEnclosure, VerifiedLeastSquares, VerifiedWeightedLeastSquares,
        WeightedLeastSquaresError,
    },
};

/// Pair elements by logical coordinates. The inputs may have different
/// storage layouts. All operations validate the shape before arithmetic.
///
/// Decimal convenience methods preserve [`DecimalArithmetic`] semantics,
/// including any scalar rounding and IEEE special values. Use
/// [`Self::checked_zip`] to select another policy or check rational arithmetic.
pub trait CheckedArray<Rhs = Self> {
    /// Scalar type shared by both inputs.
    type Item;
    /// Owned array with the original dimensions.
    type Output;

    /// Apply a checked binary operation to each pair.
    ///
    /// # Errors
    ///
    /// Rejects unequal shapes or the first scalar failure. No partial
    /// output array is returned.
    fn checked_zip(
        &self,
        rhs: &Rhs,
        op: impl FnMut(&Self::Item, &Self::Item) -> Result<Self::Item, ConversionError>,
    ) -> Result<Self::Output, Error>;

    /// Accumulate the sum of all pairwise products, including for
    /// multidimensional inputs. Empty arrays yield an empty accumulator.
    ///
    /// # Errors
    ///
    /// Rejects unequal shapes, nonfinite terms and accumulator limits.
    fn exact_dot(&self, rhs: &Rhs) -> Result<<Self::Item as DotElement>::Accumulator, Error>
    where
        Self::Item: DotElement;

    /// Add corresponding decimals.
    ///
    /// # Errors
    ///
    /// Returns shape and scalar failures as in [`Self::checked_zip`].
    fn checked_add(&self, rhs: &Rhs) -> Result<Self::Output, Error>
    where
        Self::Item: DecimalArithmetic,
    {
        self.checked_zip(rhs, DecimalArithmetic::try_add)
    }

    /// Subtract corresponding decimals.
    ///
    /// # Errors
    ///
    /// Returns shape and scalar failures as in [`Self::checked_zip`].
    fn checked_sub(&self, rhs: &Rhs) -> Result<Self::Output, Error>
    where
        Self::Item: DecimalArithmetic,
    {
        self.checked_zip(rhs, DecimalArithmetic::try_sub)
    }

    /// Multiply corresponding decimals, rounding each product independently.
    ///
    /// # Errors
    ///
    /// Returns shape and scalar failures as in [`Self::checked_zip`].
    fn checked_mul(&self, rhs: &Rhs) -> Result<Self::Output, Error>
    where
        Self::Item: DecimalArithmetic,
    {
        self.checked_zip(rhs, DecimalArithmetic::try_mul)
    }

    /// Divide corresponding decimals.
    ///
    /// # Errors
    ///
    /// Returns shape and scalar failures as in [`Self::checked_zip`].
    fn checked_div(&self, rhs: &Rhs) -> Result<Self::Output, Error>
    where
        Self::Item: DecimalArithmetic,
    {
        self.checked_zip(rhs, DecimalArithmetic::try_div)
    }
}

mod interval_product;
pub use interval_product::{IntervalDot, VerifiedMatMul};

#[cfg(feature = "rayon")]
mod parallel;
#[cfg(feature = "rayon")]
pub use parallel::{ParallelGemm, ParallelMatMul};

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod adapters;
#[cfg(feature = "faer")]
mod faer_adapter;

pub use solve::{VerifiedComplexPseudoinverse, VerifiedPseudoinverse};

mod determinant;
pub use determinant::{DeterminantError, VerifiedComplexDeterminant, VerifiedDeterminant};
pub use solve::condition::{
    ConditionCertificate, ConditionVerification, VerifiedComplexCondition, VerifiedCondition,
};

mod solve;
pub use solve::{
    ExactDeterminant, ExactSolve, SolveError, Verification, VerificationError,
    VerifiedComplexInverse, VerifiedComplexSolve, VerifiedInverse, VerifiedSolve,
    correction::{
        CorrectionBox, CorrectionBoxError, CorrectionError, CorrectionEvidence,
        CorrectionVerification, VerifiedComplexCorrection, VerifiedComplexCorrectionBox,
        VerifiedCorrection, VerifiedCorrectionBox,
    },
};
