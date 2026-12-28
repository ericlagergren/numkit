//! Shared checks and exact kernels for sparse iterative solves.
use core::fmt;

use numkit::Rational as Q;

use super::{SparseError, Storage};

/// Failure to initialize a sparse iterative solve.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SparseSolveError {
    /// Input is rectangular.
    NonSquare {
        /// Number of rows.
        rows: usize,
        /// Number of columns.
        columns: usize,
    },
    /// A stored nonzero differs from the transposed entry.
    Asymmetric {
        /// Zero-based row of the stored entry.
        row: usize,
        /// Zero-based column of the stored entry.
        column: usize,
    },
    /// The absolute residual tolerance must be nonnegative.
    NegativeTolerance,
    /// GMRES requires a positive cycle length.
    ZeroRestart,
    /// Response length, workspace budget or allocation failure.
    Storage(SparseError),
}

impl From<SparseError> for SparseSolveError {
    fn from(error: SparseError) -> Self {
        Self::Storage(error)
    }
}

impl fmt::Display for SparseSolveError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::NonSquare { rows, columns } => {
                write!(f, "expected a square matrix, got {rows} × {columns}")
            }
            Self::Asymmetric { row, column } => write!(
                f,
                "matrix entry ({row}, {column}) differs from its transpose"
            ),
            Self::NegativeTolerance => f.write_str("negative residual tolerance"),
            Self::ZeroRestart => f.write_str("zero GMRES restart length"),
            Self::Storage(error) => error.fmt(f),
        }
    }
}

impl core::error::Error for SparseSolveError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        if let Self::Storage(e) = self {
            Some(e)
        } else {
            None
        }
    }
}

pub(super) fn validate(
    a: &Storage<Q>,
    csc: bool,
    length: usize,
    tolerance: &Q,
) -> Result<(), SparseSolveError> {
    let n = a.segments;
    if n != a.bound {
        let (rows, columns) = if csc { (a.bound, n) } else { (n, a.bound) };
        return Err(SparseSolveError::NonSquare { rows, columns });
    }
    if length != n {
        return Err(SparseError::Length {
            expected: n,
            actual: length,
        }
        .into());
    }
    if tolerance < &Q::ZERO {
        return Err(SparseSolveError::NegativeTolerance);
    }

    Ok(())
}

pub(super) fn dot(a: &[Q], b: &[Q]) -> Q {
    a.iter().zip(b).map(|(x, y)| x * y).sum()
}

pub(super) fn apply(a: &Storage<Q>, csc: bool, direction: &[Q], image: &mut [Q]) {
    if csc {
        image.fill(Q::ZERO);
        for (value, pair) in direction.iter().zip(a.offsets.windows(2)) {
            for k in pair[0]..pair[1] {
                image[a.indices[k]] += &a.values[k] * value;
            }
        }
    } else {
        for (value, pair) in image.iter_mut().zip(a.offsets.windows(2)) {
            *value = (pair[0]..pair[1])
                .map(|k| &a.values[k] * &direction[a.indices[k]])
                .sum();
        }
    }
}
