//! Uniform enclosures for Cartesian complex systems.
use super::{Verification, VerificationError};

/// Verified solutions for matrices and vectors of `Complex<Interval<Decimal>>`.
pub trait VerifiedComplexSolve<Rhs> {
    /// Owned vector of rectangular solution enclosures.
    type Output;

    /// Enclose solutions of Ax = b for independent real and imaginary
    /// intervals, rounding outward to `precision` significant digits.
    /// The defect and radius use the infinity norm over all real and
    /// imaginary coordinates. A singular midpoint reports the original
    /// zero-based complex column. See [`crate::Verification`].
    ///
    /// # Errors
    ///
    /// Checks the complex shapes and rejects order above 16. Precision
    /// and endpoint limits match [`crate::VerifiedSolve::verified_solve`].
    /// Arithmetic and workspace errors propagate.
    fn verified_complex_solve(
        &self,
        rhs: &Rhs,
        precision: usize,
    ) -> Result<Verification<Self::Output>, VerificationError>;
}

/// Verified inverses for square matrices of `Complex<Interval<Decimal>>`.
pub trait VerifiedComplexInverse {
    /// Owned column-major matrix of rectangular inverse enclosures.
    type Output;

    /// Enclose the inverse of every admissible matrix. One exact
    /// elimination serves all columns. The radius bounds the displacement
    /// of each real and imaginary coordinate from its exact midpoint
    /// solution before decimal rounding. It is the maximum over columns.
    ///
    /// # Errors
    ///
    /// Rejects nonsquare matrices and order above 16. Precision and
    /// endpoint limits match [`crate::VerifiedInverse::verified_inverse`].
    /// Arithmetic and workspace errors propagate.
    fn verified_complex_inverse(
        &self,
        precision: usize,
    ) -> Result<Verification<Self::Output>, VerificationError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
type Entry = numkit::Complex<numkit::Interval<numkit::Decimal>>;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, ArrayBase, Data, Ix1, Ix2, ShapeBuilder};

    use super::{
        Entry, Verification, VerificationError, VerifiedComplexInverse, VerifiedComplexSolve,
    };
    use crate::solve::{SolveError, verified::kernel};

    impl<S: Data<Elem = Entry>, B: Data<Elem = Entry>> VerifiedComplexSolve<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        type Output = Array1<Entry>;

        fn verified_complex_solve(
            &self,
            rhs: &ArrayBase<B, Ix1>,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            kernel::complex(self.dim(), self, Some(rhs.iter()), precision, |data| {
                Ok(Array1::from_vec(data))
            })
        }
    }

    impl<S: Data<Elem = Entry>> VerifiedComplexInverse for ArrayBase<S, Ix2> {
        type Output = Array2<Entry>;

        fn verified_complex_inverse(
            &self,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            kernel::complex(
                self.dim(),
                self,
                None::<core::iter::Empty<&Entry>>,
                precision,
                |data| {
                    Array2::from_shape_vec(self.dim().f(), data)
                        .map_err(|_| VerificationError::System(SolveError::Capacity))
                },
            )
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{
        Entry, Verification, VerificationError, VerifiedComplexInverse, VerifiedComplexSolve,
    };
    use crate::solve::verified::kernel;

    impl<R: Dim, C: Dim, S: Storage<Entry, R, C>, N: Dim, B: Storage<Entry, N, U1>>
        VerifiedComplexSolve<Vector<Entry, N, B>> for Matrix<Entry, R, C, S>
    {
        type Output = DVector<Entry>;

        fn verified_complex_solve(
            &self,
            rhs: &Vector<Entry, N, B>,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            kernel::complex(self.shape(), self, Some(rhs.iter()), precision, |data| {
                Ok(DVector::from_vec(data))
            })
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Entry, R, C>> VerifiedComplexInverse for Matrix<Entry, R, C, S> {
        type Output = DMatrix<Entry>;

        fn verified_complex_inverse(
            &self,
            precision: usize,
        ) -> Result<Verification<Self::Output>, VerificationError> {
            let (n, m) = self.shape();
            kernel::complex(
                (n, m),
                self,
                None::<core::iter::Empty<&Entry>>,
                precision,
                |data| Ok(DMatrix::from_vec(n, m, data)),
            )
        }
    }
}
