//! Shared checks and exact kernels for sparse iterative solves.
use core::fmt;

use numkit::Rational as Q;

use super::{SparseError, Storage};

/// Failure to initialize a sparse iterative solve.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SparseSolveError {
    /// A decimal matrix entry, response or tolerance is nonfinite.
    NonFinite,
    /// Unsupported decimal precision or coefficient range.
    DecimalLimit,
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
    /// Lanczos requires a nonzero starting vector.
    ZeroSeed,
    /// Unsupported Lanczos step or bisection count.
    LanczosLimit,
    /// Vector length, workspace budget or allocation failure.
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
            Self::NonFinite => f.write_str("nonfinite sparse solver input"),
            Self::DecimalLimit => f.write_str("sparse solver precision or decimal range exceeded"),
            Self::NonSquare { rows, columns } => {
                write!(f, "expected a square matrix, got {rows} × {columns}")
            }
            Self::Asymmetric { row, column } => write!(
                f,
                "matrix entry ({row}, {column}) differs from its transpose"
            ),
            Self::NegativeTolerance => f.write_str("negative residual tolerance"),
            Self::ZeroRestart => f.write_str("zero GMRES restart length"),
            Self::ZeroSeed => f.write_str("Lanczos needs a nonzero seed"),
            Self::LanczosLimit => f.write_str("Lanczos step or bisection limit exceeded"),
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

pub(super) fn square<T>(a: &Storage<T>, csc: bool, length: usize) -> Result<(), SparseSolveError> {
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
    Ok(())
}

// After the symmetry check, either storage order gives the rows of A.
// The transpose may omit an explicitly stored zero. Every nonzero must
// have an equal stored counterpart, including when the reverse is zero.
pub(super) fn symmetric<T: PartialEq>(
    a: &Storage<T>,
    csc: bool,
    zero: &T,
) -> Result<(), SparseSolveError> {
    for (i, pair) in a.offsets.windows(2).enumerate() {
        for k in pair[0]..pair[1] {
            let j = a.indices[k];
            if i == j || &a.values[k] == zero {
                continue;
            }
            let range = a.offsets[j]..a.offsets[j + 1];
            let equal = a.indices[range.clone()]
                .binary_search(&i)
                .is_ok_and(|index| a.values[range.start + index] == a.values[k]);
            if !equal {
                let (row, column) = if csc { (j, i) } else { (i, j) };
                return Err(SparseSolveError::Asymmetric { row, column });
            }
        }
    }
    Ok(())
}

pub(super) fn validate(
    a: &Storage<Q>,
    csc: bool,
    length: usize,
    tolerance: &Q,
) -> Result<(), SparseSolveError> {
    square(a, csc, length)?;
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
