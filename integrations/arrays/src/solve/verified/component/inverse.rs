//! Componentwise bounds on columns of real and complex interval inverses.

use super::{ComponentCertificate, VerificationError};

/// Result of verifying every column of an inverse with a strict inclusion.
#[derive(Debug, Clone, PartialEq)]
pub enum ComponentInverseVerification<M> {
    /// Every admissible matrix has an inverse inside the entrywise bounds.
    Certified {
        /// Outward-rounded inverse enclosures in logical matrix order.
        bounds: M,
        /// Exact evidence for each column, in order. For complex entries
        /// each certificate interleaves the real and imaginary coordinates.
        columns: Vec<ComponentCertificate>,
    },
    /// At least the midpoint matrix is singular.
    SingularMidpoint {
        /// First zero-based column without a pivot in the original matrix.
        column: usize,
    },
    /// The comparison system was singular or a strict inclusion failed.
    /// Invertibility of the original family remains undecided.
    Unresolved,
}

/// Verify interval matrix inverses with a separate bound per coordinate.
pub trait VerifiedComponentInverse {
    /// Owned column-major matrix of inverse entry enclosures.
    type Output;

    /// Enclose every admissible inverse of a matrix of `Interval<Decimal>`.
    /// Reuse one midpoint inverse and at most one comparison inverse
    /// across all columns. A certificate can succeed when the uniform
    /// comparison in [`crate::VerifiedInverse`] fails.
    ///
    /// # Errors
    ///
    /// Shape, order (at most 32), precision and input limits match
    /// [`crate::VerifiedInverse::verified_inverse`]. Arithmetic and
    /// workspace errors propagate.
    fn verified_component_inverse(
        &self,
        precision: usize,
    ) -> Result<ComponentInverseVerification<Self::Output>, VerificationError>;
}

/// Verify complex interval inverses with separate real and imaginary bounds.
pub trait VerifiedComplexComponentInverse {
    /// Owned column-major matrix of rectangular inverse enclosures.
    type Output;

    /// Enclose every admissible inverse of a matrix of
    /// `Complex<Interval<Decimal>>`. The real block comparison uses
    /// one midpoint inverse and at most one comparison inverse. It
    /// returns one certificate per original complex column.
    ///
    /// # Errors
    ///
    /// Shape, order (at most 16), precision and input limits match
    /// [`crate::VerifiedComplexInverse::verified_complex_inverse`].
    /// Arithmetic and workspace errors propagate.
    fn verified_complex_component_inverse(
        &self,
        precision: usize,
    ) -> Result<ComponentInverseVerification<Self::Output>, VerificationError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
type Bounds = numkit::Interval<numkit::Decimal>;

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
type Entry = numkit::Complex<Bounds>;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2, ShapeBuilder};

    use super::{
        super::kernel, Bounds, ComponentInverseVerification, Entry, VerificationError,
        VerifiedComplexComponentInverse, VerifiedComponentInverse,
    };
    use crate::SolveError;

    impl<S: Data<Elem = Bounds>> VerifiedComponentInverse for ArrayBase<S, Ix2> {
        type Output = Array2<Bounds>;

        fn verified_component_inverse(
            &self,
            precision: usize,
        ) -> Result<ComponentInverseVerification<Self::Output>, VerificationError> {
            kernel::inverse(self.dim(), self, precision, |data| {
                Array2::from_shape_vec(self.dim().f(), data)
                    .map_err(|_| VerificationError::System(SolveError::Capacity))
            })
        }
    }

    impl<S: Data<Elem = Entry>> VerifiedComplexComponentInverse for ArrayBase<S, Ix2> {
        type Output = Array2<Entry>;

        fn verified_complex_component_inverse(
            &self,
            precision: usize,
        ) -> Result<ComponentInverseVerification<Self::Output>, VerificationError> {
            kernel::complex_inverse(self.dim(), self, precision, |data| {
                Array2::from_shape_vec(self.dim().f(), data)
                    .map_err(|_| VerificationError::System(SolveError::Capacity))
            })
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};

    use super::{
        super::kernel, Bounds, ComponentInverseVerification, Entry, VerificationError,
        VerifiedComplexComponentInverse, VerifiedComponentInverse,
    };

    impl<R: Dim, C: Dim, S: Storage<Bounds, R, C>> VerifiedComponentInverse
        for Matrix<Bounds, R, C, S>
    {
        type Output = DMatrix<Bounds>;

        fn verified_component_inverse(
            &self,
            precision: usize,
        ) -> Result<ComponentInverseVerification<Self::Output>, VerificationError> {
            let (n, m) = self.shape();
            kernel::inverse((n, m), self, precision, |data| {
                Ok(DMatrix::from_vec(n, m, data))
            })
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Entry, R, C>> VerifiedComplexComponentInverse
        for Matrix<Entry, R, C, S>
    {
        type Output = DMatrix<Entry>;

        fn verified_complex_component_inverse(
            &self,
            precision: usize,
        ) -> Result<ComponentInverseVerification<Self::Output>, VerificationError> {
            let (n, m) = self.shape();
            kernel::complex_inverse((n, m), self, precision, |data| {
                Ok(DMatrix::from_vec(n, m, data))
            })
        }
    }
}
