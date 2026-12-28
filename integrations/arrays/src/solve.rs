//! Exact elimination for matrices of arbitrary-precision rationals.
use core::fmt;

use numkit::Rational;
pub(crate) use verified::least_squares;

mod verified;
pub(crate) use verified::condition;
#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
pub(crate) use verified::kernel::{
    checked_context as verification_context, exact as verification_endpoint,
};
pub use verified::{
    Verification, VerificationError, VerifiedComplexInverse, VerifiedComplexPseudoinverse,
    VerifiedComplexSolve, VerifiedInverse, VerifiedPseudoinverse, VerifiedSolve,
};

/// Failure to compute a determinant or solve a square system.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SolveError {
    /// The coefficient matrix is rectangular.
    NonSquare {
        /// Number of rows.
        rows: usize,
        /// Number of columns.
        columns: usize,
    },
    /// The right-hand side has the wrong length.
    Length {
        /// Number of equations.
        expected: usize,
        /// Number of supplied entries.
        actual: usize,
    },
    /// The dense working matrix could not be reserved.
    Capacity,
    /// The coefficient matrix has no unique solution for any right-hand side.
    Singular {
        /// First zero-based column without an available pivot.
        column: usize,
    },
}

impl fmt::Display for SolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonSquare { rows, columns } => {
                write!(f, "expected a square matrix, got {rows} × {columns}")
            }
            Self::Length { expected, actual } => write!(
                f,
                "expected {expected} right-hand side entries, got {actual}"
            ),
            Self::Capacity => f.write_str("cannot reserve working matrix"),
            Self::Singular { column } => write!(f, "singular matrix at column {column}"),
        }
    }
}

impl core::error::Error for SolveError {}

/// Determinant of a square matrix of [`Rational`] entries.
pub trait ExactDeterminant {
    /// Return the exact determinant, including zero for singular matrices
    /// and one for the empty 0 × 0 matrix.
    ///
    /// # Errors
    ///
    /// Rejects rectangular matrices and failure to reserve the working matrix.
    fn exact_determinant(&self) -> Result<Rational, SolveError>;
}

/// Exact square linear systems over [`Rational`].
pub trait ExactSolve<Rhs> {
    /// Owned solution vector, an ndarray `Array1` or nalgebra `DVector`.
    type Output;

    /// Solve `self * x = rhs` for a unique vector `x`. A 0 × 0 matrix
    /// and an empty right-hand side give the empty solution.
    ///
    /// # Errors
    ///
    /// Rejects rectangular matrices, mismatched lengths and failure to
    /// reserve the working matrix. [`SolveError::Singular`] includes both
    /// inconsistent and underdetermined systems.
    fn exact_solve(&self, rhs: &Rhs) -> Result<Self::Output, SolveError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod elimination {
    use core::ops::Index;

    use super::{Rational, SolveError};

    pub(super) fn dimensions(
        (rows, columns): (usize, usize),
        rhs_len: Option<usize>,
    ) -> Result<(), SolveError> {
        if rows != columns {
            return Err(SolveError::NonSquare { rows, columns });
        }
        if let Some(actual) = rhs_len
            && actual != rows
        {
            return Err(SolveError::Length {
                expected: rows,
                actual,
            });
        }
        Ok(())
    }

    // Reserve a row-major copy. An optional extra column carries the
    // right-hand side through exactly the same row operations.
    fn workspace(
        (rows, columns): (usize, usize),
        rhs_len: Option<usize>,
    ) -> Result<Vec<Rational>, SolveError> {
        dimensions((rows, columns), rhs_len)?;
        let len = rows
            .checked_mul(columns)
            .and_then(|count| count.checked_add(rhs_len.unwrap_or(0)))
            .ok_or(SolveError::Capacity)?;
        let mut entries = Vec::new();
        entries
            .try_reserve_exact(len)
            .map_err(|_| SolveError::Capacity)?;
        Ok(entries)
    }

    // Return the parity of row exchanges or the first missing pivot.
    fn eliminate(a: &mut [Rational], n: usize, width: usize) -> Result<bool, usize> {
        let mut odd = false;
        for k in 0..n {
            let active = &mut a[k * width..];
            let pivot = active
                .chunks_exact(width)
                .position(|row| row[k] != Rational::ZERO)
                .ok_or(k)?;
            let (head, rest) = active.split_at_mut(width);
            if pivot != 0 {
                head.swap_with_slice(&mut rest[(pivot - 1) * width..pivot * width]);
                odd = !odd;
            }
            for row in rest.chunks_exact_mut(width) {
                if row[k] == Rational::ZERO {
                    continue;
                }
                let factor = &row[k] / &head[k];
                row[k] = Rational::ZERO;
                for (value, entry) in row[k + 1..].iter_mut().zip(&head[k + 1..]) {
                    *value -= &factor * entry;
                }
            }
        }
        Ok(odd)
    }

    pub(super) fn determinant(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Rational>,
    ) -> Result<Rational, SolveError> {
        let n = shape.0;
        let mut a = workspace(shape, None)?;
        for i in 0..n {
            a.extend((0..n).map(|j| matrix[(i, j)].clone()));
        }
        let Ok(odd) = eliminate(&mut a, n, n) else {
            return Ok(Rational::ZERO);
        };
        let mut det = if odd { -Rational::ONE } else { Rational::ONE };
        for i in 0..n {
            det *= &a[i * n + i];
        }
        Ok(det)
    }

    pub(super) fn solve<'a>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Rational>,
        rhs: impl ExactSizeIterator<Item = &'a Rational>,
    ) -> Result<Vec<Rational>, SolveError> {
        let n = shape.0;
        let mut a = workspace(shape, Some(rhs.len()))?;
        for (i, b) in rhs.enumerate() {
            a.extend((0..n).map(|j| matrix[(i, j)].clone()));
            a.push(b.clone());
        }
        let width = n + 1;
        eliminate(&mut a, n, width).map_err(|column| SolveError::Singular { column })?;

        Ok(back_substitute(&a, n, width, n))
    }

    // Invert a size-checked midpoint matrix by augmenting it with the
    // identity. All columns share one pivot search and elimination.
    pub(super) fn inverse(matrix: &[Rational], n: usize) -> Result<Vec<Vec<Rational>>, SolveError> {
        let width = 2 * n;
        let mut a = Vec::new();
        a.try_reserve_exact(n * width)
            .map_err(|_| SolveError::Capacity)?;
        for i in 0..n {
            a.extend_from_slice(&matrix[i * n..(i + 1) * n]);
            a.extend((0..n).map(|j| {
                if j == i {
                    Rational::ONE
                } else {
                    Rational::ZERO
                }
            }));
        }
        eliminate(&mut a, n, width).map_err(|column| SolveError::Singular { column })?;
        Ok((n..width)
            .map(|j| back_substitute(&a, n, width, j))
            .collect())
    }

    fn back_substitute(a: &[Rational], n: usize, width: usize, rhs: usize) -> Vec<Rational> {
        let mut x = vec![Rational::ZERO; n];
        for (i, row) in a.chunks_exact(width).enumerate().rev() {
            let mut value = row[rhs].clone();
            for (coefficient, known) in row[i + 1..n].iter().zip(&x[i + 1..]) {
                value -= coefficient * known;
            }
            x[i] = value / &row[i];
        }
        x
    }
}

pub(crate) mod fit;
pub(crate) use verified::{component, correction};

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, ArrayBase, Data, Ix1, Ix2};

    use super::{ExactDeterminant, ExactSolve, Rational, SolveError, elimination};

    impl<S: Data<Elem = Rational>> ExactDeterminant for ArrayBase<S, Ix2> {
        fn exact_determinant(&self) -> Result<Rational, SolveError> {
            elimination::determinant(self.dim(), self)
        }
    }

    impl<S: Data<Elem = Rational>, B: Data<Elem = Rational>> ExactSolve<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        type Output = Array1<Rational>;

        fn exact_solve(&self, rhs: &ArrayBase<B, Ix1>) -> Result<Self::Output, SolveError> {
            elimination::solve(self.dim(), self, rhs.iter()).map(Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{ExactDeterminant, ExactSolve, Rational, SolveError, elimination};

    impl<R: Dim, C: Dim, S: Storage<Rational, R, C>> ExactDeterminant for Matrix<Rational, R, C, S> {
        fn exact_determinant(&self) -> Result<Rational, SolveError> {
            elimination::determinant(self.shape(), self)
        }
    }

    impl<R: Dim, C: Dim, S: Storage<Rational, R, C>, N: Dim, B: Storage<Rational, N, U1>>
        ExactSolve<Vector<Rational, N, B>> for Matrix<Rational, R, C, S>
    {
        type Output = DVector<Rational>;

        fn exact_solve(&self, rhs: &Vector<Rational, N, B>) -> Result<Self::Output, SolveError> {
            elimination::solve(self.shape(), self, rhs.iter()).map(DVector::from_vec)
        }
    }
}
