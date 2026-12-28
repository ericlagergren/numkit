//! Thin Householder QR for rectangular decimal matrices.

use core::fmt;

use numkit::{Context, Status};

/// Failure to compute decimal QR factors or a least-squares solution.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum QrError {
    /// Matrix dimensions, precision or arithmetic workspace limits exceeded.
    Limit,
    /// A matrix or right-hand side entry is infinite or NaN.
    NonFinite,
    /// The factors have more columns in R than rows in Q.
    Wide,
    /// Right-hand side length differs from the number of rows in Q.
    Length {
        /// Number of rows.
        expected: usize,
        /// Supplied length.
        actual: usize,
    },
    /// The absolute diagonal cutoff is negative or nonfinite.
    InvalidCutoff,
    /// A diagonal magnitude in R is at or below the supplied cutoff.
    SmallDiagonal {
        /// First offending zero-based index.
        column: usize,
    },
    /// Overflow, underflow or a nonfinite result. Carries the conditions
    /// raised so far by this operation.
    Arithmetic(Status),
}

impl fmt::Display for QrError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Limit => f.write_str("QR size, precision or arithmetic limit exceeded"),
            Self::NonFinite => f.write_str("QR requires finite operands"),
            Self::Wide => f.write_str("least squares requires at least as many rows as columns"),
            Self::Length { expected, actual } => {
                write!(f, "expected {expected} entries, got {actual}")
            }
            Self::InvalidCutoff => f.write_str("QR cutoff must be finite and nonnegative"),
            Self::SmallDiagonal { column } => write!(f, "small diagonal at column {column}"),
            Self::Arithmetic(status) => write!(f, "QR arithmetic failed with {status:?}"),
        }
    }
}

impl core::error::Error for QrError {}

/// Owned thin factors approximating A = Q R. For an m × n input, k = min(m, n).
#[derive(Clone, Debug)]
pub struct Qr<M> {
    q: M,
    r: M,
}

impl<M> Qr<M> {
    /// Borrow the m × k matrix of approximately orthonormal columns.
    pub fn q(&self) -> &M {
        &self.q
    }

    /// Borrow the k × n upper trapezoidal matrix.
    pub fn r(&self) -> &M {
        &self.r
    }
}

/// Unpivoted Householder QR of a rectangular matrix of `numkit::Decimal`.
pub trait DecimalQr {
    /// Owned matrix in the input library.
    type Output;

    /// Compute thin factors, including for empty and rank-deficient inputs.
    /// Reflections use 12 extra digits and nearest-even rounding with wide
    /// exponent bounds. Round both factors into the supplied context.
    /// Status includes internal and final operations. Traps remain deferred.
    ///
    /// # Errors
    ///
    /// Each dimension is limited to 64, precision to 1024, and each nonzero
    /// input to 1024 digits and absolute adjusted exponent 1024.
    /// Rejects nonfinite inputs, excessive intermediate exponents or dot
    /// product spans, overflow and underflow.
    fn decimal_qr(&self, cx: &mut Context) -> Result<Qr<Self::Output>, QrError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel;

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
pub(crate) use kernel::similarity;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, ArrayBase, Data, Ix1, Ix2};
    use numkit::Decimal;

    use super::{Context, DecimalQr, Qr, QrError, kernel};

    impl<S: Data<Elem = Decimal>> DecimalQr for ArrayBase<S, Ix2> {
        type Output = Array2<Decimal>;

        fn decimal_qr(&self, cx: &mut Context) -> Result<Qr<Self::Output>, QrError> {
            let (m, n) = self.dim();
            let k = m.min(n);
            let (q, r) = kernel::factor((m, n), self, cx)?;
            Ok(Qr {
                q: Array2::from_shape_vec((m, k), q).map_err(|_| QrError::Limit)?,
                r: Array2::from_shape_vec((k, n), r).map_err(|_| QrError::Limit)?,
            })
        }
    }

    impl Qr<Array2<Decimal>> {
        /// Solve R x = Qᵀ b for a square or tall input of full column rank.
        /// Choose an absolute diagonal cutoff in the units of R. A zero
        /// cutoff only rejects exact zeros in the returned factors.
        ///
        /// # Errors
        ///
        /// Rejects wide systems, mismatched lengths, invalid cutoffs,
        /// small diagonal entries and the arithmetic and input limits of
        /// [`DecimalQr`]. The diagonal test cannot certify rank.
        pub fn least_squares<S: Data<Elem = Decimal>>(
            &self,
            rhs: &ArrayBase<S, Ix1>,
            cutoff: &Decimal,
            cx: &mut Context,
        ) -> Result<Array1<Decimal>, QrError> {
            kernel::solve(
                self,
                (self.q.nrows(), self.r.ncols()),
                rhs.iter(),
                cutoff,
                cx,
            )
            .map(Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Dim, Matrix, Storage, U1, Vector};
    use numkit::Decimal;

    use super::{Context, DecimalQr, Qr, QrError, kernel};

    impl<R: Dim, C: Dim, S: Storage<Decimal, R, C>> DecimalQr for Matrix<Decimal, R, C, S> {
        type Output = DMatrix<Decimal>;

        fn decimal_qr(&self, cx: &mut Context) -> Result<Qr<Self::Output>, QrError> {
            let (m, n) = self.shape();
            let k = m.min(n);
            let (q, r) = kernel::factor((m, n), self, cx)?;
            Ok(Qr {
                q: DMatrix::from_row_iterator(m, k, q),
                r: DMatrix::from_row_iterator(k, n, r),
            })
        }
    }

    impl Qr<DMatrix<Decimal>> {
        /// Solve R x = Qᵀ b for a square or tall input of full column rank.
        /// Choose an absolute diagonal cutoff in the units of R. A zero
        /// cutoff only rejects exact zeros in the returned factors.
        ///
        /// # Errors
        ///
        /// Rejects wide systems, mismatched lengths, invalid cutoffs,
        /// small diagonal entries and the arithmetic and input limits of
        /// [`DecimalQr`]. The diagonal test cannot certify rank.
        pub fn least_squares<N: Dim, S: Storage<Decimal, N, U1>>(
            &self,
            rhs: &Vector<Decimal, N, S>,
            cutoff: &Decimal,
            cx: &mut Context,
        ) -> Result<DVector<Decimal>, QrError> {
            kernel::solve(
                self,
                (self.q.nrows(), self.r.ncols()),
                rhs.iter(),
                cutoff,
                cx,
            )
            .map(DVector::from_vec)
        }
    }
}
