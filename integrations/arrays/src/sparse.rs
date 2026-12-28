//! Canonical compressed sparse matrices and unrounded products.
use core::{fmt, mem::size_of};

use numkit::ConversionError;

use crate::DotElement;

mod cg;
mod decimal_cg;
mod gmres;
mod iterative;
mod lanczos;
pub use cg::{CgReport, CgStop};
pub use decimal_cg::{DecimalCgReport, DecimalCgStop};
pub use gmres::{GmresReport, GmresStop};
pub use iterative::SparseSolveError;
pub use lanczos::{LanczosReport, LanczosStop, RitzEstimate};

/// Default byte limit for newly requested sparse operation buffers (256 MiB).
///
/// Counts vector element storage, charging at least one byte per element.
/// Excludes existing input buffers, allocation overhead and any allocations
/// internal to scalar values or their accumulators.
pub const DEFAULT_SPARSE_BYTES: usize = 256 * 1024 * 1024;

/// Failure to validate, convert or multiply a compressed sparse matrix.
#[derive(Debug, Clone, PartialEq, Eq)]
pub enum SparseError {
    /// The compressed axis needs one offset per segment and a final end.
    OffsetCount {
        /// Required number of offsets.
        expected: usize,
        /// Supplied number of offsets.
        actual: usize,
    },
    /// The number of values differs from the number of indices.
    ValueCount {
        /// Number of stored indices.
        expected: usize,
        /// Number of supplied values.
        actual: usize,
    },
    /// An offset decreases, exceeds the storage length, or has an invalid endpoint.
    Offset {
        /// Zero-based position in the offsets.
        position: usize,
    },
    /// An index lies outside the uncompressed axis.
    Index {
        /// Zero-based position in the indices.
        position: usize,
        /// Supplied index.
        index: usize,
        /// Exclusive upper bound.
        bound: usize,
    },
    /// Duplicate or decreasing indices within a segment.
    Order {
        /// Zero-based position of the second index in the pair.
        position: usize,
    },
    /// The vector length differs from the column count.
    Length {
        /// Number of columns.
        expected: usize,
        /// Supplied vector length.
        actual: usize,
    },
    /// A stored product failed in compressed storage order.
    Product {
        /// Zero-based matrix row.
        row: usize,
        /// Zero-based matrix column.
        column: usize,
        /// Underlying exact reduction error.
        source: ConversionError,
    },
    /// Newly requested buffer storage exceeds the caller's budget.
    Limit {
        /// Required bytes.
        required: usize,
        /// Accepted bytes.
        limit: usize,
    },
    /// A length or byte count overflowed, or a buffer could not be reserved.
    Capacity,
}

impl fmt::Display for SparseError {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::OffsetCount { expected, actual } => {
                write!(f, "expected {expected} offsets, got {actual}")
            }
            Self::ValueCount { expected, actual } => {
                write!(f, "expected {expected} stored values, got {actual}")
            }
            Self::Offset { position } => write!(f, "invalid sparse offset at position {position}"),
            Self::Index {
                position,
                index,
                bound,
            } => write!(
                f,
                "index {index} at position {position} is outside 0..{bound}"
            ),
            Self::Order { position } => {
                write!(f, "sparse indices do not increase at position {position}")
            }
            Self::Length { expected, actual } => {
                write!(f, "expected vector length {expected}, got {actual}")
            }
            Self::Product {
                row,
                column,
                source,
            } => write!(f, "{source} at ({row}, {column})"),
            Self::Limit { required, limit } => write!(
                f,
                "sparse buffers require {required} bytes with limit {limit}"
            ),
            Self::Capacity => f.write_str("sparse storage size overflow or reservation failure"),
        }
    }
}

impl core::error::Error for SparseError {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        if let Self::Product { source, .. } = self {
            Some(source)
        } else {
            None
        }
    }
}

fn bytes<T>(count: usize) -> Result<usize, SparseError> {
    count
        .checked_mul(size_of::<T>().max(1))
        .filter(|&len| len <= isize::MAX as usize)
        .ok_or(SparseError::Capacity)
}

fn budget(required: usize, limit: usize) -> Result<(), SparseError> {
    if required > limit {
        Err(SparseError::Limit { required, limit })
    } else {
        Ok(())
    }
}

fn buffer<T>(len: usize) -> Result<Vec<T>, SparseError> {
    let mut data = Vec::new();
    data.try_reserve_exact(len)
        .map_err(|_| SparseError::Capacity)?;
    Ok(data)
}

#[derive(Debug, Clone, PartialEq, Eq)]
struct Storage<T> {
    segments: usize,
    bound: usize,
    offsets: Vec<usize>,
    indices: Vec<usize>,
    values: Vec<T>,
}

impl<T> Storage<T> {
    fn new(
        segments: usize,
        bound: usize,
        offsets: Vec<usize>,
        indices: Vec<usize>,
        values: Vec<T>,
    ) -> Result<Self, SparseError> {
        let expected = segments.checked_add(1).ok_or(SparseError::Capacity)?;
        if offsets.len() != expected {
            return Err(SparseError::OffsetCount {
                expected,
                actual: offsets.len(),
            });
        }
        let len = indices.len();
        if values.len() != len {
            return Err(SparseError::ValueCount {
                expected: len,
                actual: values.len(),
            });
        }
        if offsets[0] != 0 {
            return Err(SparseError::Offset { position: 0 });
        }
        for (segment, pair) in offsets.windows(2).enumerate() {
            let (start, end) = (pair[0], pair[1]);
            if end < start || end > len {
                return Err(SparseError::Offset {
                    position: segment + 1,
                });
            }
            let mut last = None;
            for (k, &index) in indices[start..end].iter().enumerate() {
                if index >= bound {
                    return Err(SparseError::Index {
                        position: start + k,
                        index,
                        bound,
                    });
                }
                if last.is_some_and(|i| index <= i) {
                    return Err(SparseError::Order {
                        position: start + k,
                    });
                }
                last = Some(index);
            }
        }
        if offsets[segments] != len {
            return Err(SparseError::Offset { position: segments });
        }
        Ok(Self {
            segments,
            bound,
            offsets,
            indices,
            values,
        })
    }

    fn segment(&self, i: usize) -> Option<(&[usize], &[T])> {
        if i >= self.segments {
            return None;
        }
        let range = self.offsets[i]..self.offsets[i + 1];
        Some((&self.indices[range.clone()], &self.values[range]))
    }

    // Stable counting sort by minor index. Reuse the output offsets as
    // write cursors, then move each entry to its destination by cycles.
    fn convert(mut self, limit: usize) -> Result<Self, SparseError> {
        let len = self.bound.checked_add(1).ok_or(SparseError::Capacity)?;
        let count = self.indices.len();
        let required = bytes::<usize>(len)?
            .checked_add(bytes::<usize>(count)?)
            .ok_or(SparseError::Capacity)?;
        budget(required, limit)?;
        let mut starts = buffer::<usize>(len)?;
        let mut destination = buffer::<usize>(count)?;
        starts.resize(len, 0);
        for &i in &self.indices {
            starts[i + 1] += 1;
        }
        let mut total = 0;
        for x in &mut starts {
            total += *x;
            *x = total;
        }
        for (segment, pair) in self.offsets.windows(2).enumerate() {
            for index in &mut self.indices[pair[0]..pair[1]] {
                destination.push(starts[*index]);
                starts[*index] += 1;
                *index = segment;
            }
        }
        // Each cursor now points to the end of its segment.
        starts.rotate_right(1);
        starts[0] = 0;
        for i in 0..count {
            while destination[i] != i {
                let j = destination[i];
                self.indices.swap(i, j);
                self.values.swap(i, j);
                destination.swap(i, j);
            }
        }
        Ok(Self {
            segments: self.bound,
            bound: self.segments,
            offsets: starts,
            indices: self.indices,
            values: self.values,
        })
    }
}

impl<T: DotElement> Storage<T> {
    fn matvec(
        &self,
        x: &[T],
        column_major: bool,
        limit: usize,
    ) -> Result<Vec<T::Accumulator>, SparseError> {
        let (rows, columns) = if column_major {
            (self.bound, self.segments)
        } else {
            (self.segments, self.bound)
        };
        if x.len() != columns {
            return Err(SparseError::Length {
                expected: columns,
                actual: x.len(),
            });
        }
        budget(bytes::<T::Accumulator>(rows)?, limit)?;
        let mut result = buffer(rows)?;
        result.resize_with(rows, T::Accumulator::default);
        for (segment, pair) in self.offsets.windows(2).enumerate() {
            for p in pair[0]..pair[1] {
                let index = self.indices[p];
                let (row, column) = if column_major {
                    (index, segment)
                } else {
                    (segment, index)
                };
                T::add_product(&mut result[row], &self.values[p], &x[column]).map_err(
                    |source| SparseError::Product {
                        row,
                        column,
                        source,
                    },
                )?;
            }
        }
        Ok(result)
    }
}

/// Compressed sparse rows. Each row has strictly increasing column
/// indices. Explicit zeros retain their original representations.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CsrMatrix<T>(Storage<T>);

/// Compressed sparse columns. Each column has strictly increasing row
/// indices. Explicit zeros retain their original representations.
#[derive(Debug, Clone, PartialEq, Eq)]
pub struct CscMatrix<T>(Storage<T>);

macro_rules! compressed {
    ($name:ident, $other:ident, $csc:expr, $segment:ident, $convert:ident, $limited:ident) => {
        impl<T> $name<T> {
            /// Validate and take ownership of zero-based compressed storage.
            /// Each row (CSR) or column (CSC) is one segment. Offsets start
            /// at zero and end at the stored count. Adjacent equal offsets
            /// describe an empty segment. Stored values are never inspected.
            ///
            /// # Errors
            ///
            /// Rejects offset count overflow, malformed offsets, mismatched
            /// value and index counts, out-of-range indices, duplicates and
            /// decreasing indices within a segment.
            pub fn new(
                rows: usize,
                columns: usize,
                offsets: Vec<usize>,
                indices: Vec<usize>,
                values: Vec<T>,
            ) -> Result<Self, SparseError> {
                let (segments, bound) = if $csc {
                    (columns, rows)
                } else {
                    (rows, columns)
                };
                Ok(Self(Storage::new(
                    segments, bound, offsets, indices, values,
                )?))
            }

            /// Number of matrix rows and columns.
            pub fn shape(&self) -> (usize, usize) {
                if $csc {
                    (self.0.bound, self.0.segments)
                } else {
                    (self.0.segments, self.0.bound)
                }
            }

            /// Number of stored entries, counting explicit zeros.
            pub fn nnz(&self) -> usize {
                self.0.values.len()
            }

            /// Segment starts followed by the total count.
            pub fn offsets(&self) -> &[usize] {
                &self.0.offsets
            }

            /// Zero-based minor indices in storage order.
            pub fn indices(&self) -> &[usize] {
                &self.0.indices
            }

            /// Stored values in the same order as the indices.
            pub fn values(&self) -> &[T] {
                &self.0.values
            }

            /// Borrow a segment as parallel index and value slices.
            /// Returns `None` for an out-of-range segment.
            pub fn $segment(&self, index: usize) -> Option<(&[usize], &[T])> {
                self.0.segment(index)
            }

            /// Recover the original offset, index and value vectors.
            pub fn into_parts(self) -> (Vec<usize>, Vec<usize>, Vec<T>) {
                (self.0.offsets, self.0.indices, self.0.values)
            }

            /// Transpose in constant time, exchanging the shape and
            /// compression direction without moving any stored entries.
            pub fn transpose(self) -> $other<T> {
                $other(self.0)
            }

            /// Change compression direction while preserving the shape and
            /// all stored values. Uses [`DEFAULT_SPARSE_BYTES`].
            ///
            /// # Errors
            ///
            /// Returns a budget or capacity error before permuting entries.
            pub fn $convert(self) -> Result<$other<T>, SparseError> {
                self.$limited(DEFAULT_SPARSE_BYTES)
            }

            /// Change compression direction with a byte limit on the new
            /// offset vector and one scratch `usize` per stored entry.
            ///
            /// # Errors
            ///
            /// Returns [`SparseError::Limit`] or [`SparseError::Capacity`]
            /// before permuting entries if the buffers cannot be allocated.
            pub fn $limited(self, limit: usize) -> Result<$other<T>, SparseError> {
                self.0.convert(limit).map($other)
            }
        }

        impl<T: DotElement> $name<T> {
            /// Multiply by a dense vector, returning one exact reduction
            /// state per row. An empty row gives the default state. Only
            /// stored entries participate, including explicit zeros.
            /// Uses [`DEFAULT_SPARSE_BYTES`] for the output buffer.
            ///
            /// # Errors
            ///
            /// Rejects vector length mismatches, output budget or capacity
            /// failures, and scalar errors such as nonfinite operands.
            pub fn exact_matvec(&self, x: &[T]) -> Result<Vec<T::Accumulator>, SparseError> {
                self.exact_matvec_with_limit(x, DEFAULT_SPARSE_BYTES)
            }

            /// Multiply by a dense vector with a byte limit on the output
            /// reduction states. Per-entry arithmetic uses the scalar's
            /// own accumulator limits. Entries are read in storage order.
            ///
            /// # Errors
            ///
            /// As for [`Self::exact_matvec`]. A failed product reports its
            /// row and column. No partial reduction states are returned.
            pub fn exact_matvec_with_limit(
                &self,
                x: &[T],
                limit: usize,
            ) -> Result<Vec<T::Accumulator>, SparseError> {
                self.0.matvec(x, $csc, limit)
            }
        }
    };
}
compressed!(
    CsrMatrix,
    CscMatrix,
    false,
    row,
    into_csc,
    into_csc_with_limit
);
compressed!(
    CscMatrix,
    CsrMatrix,
    true,
    column,
    into_csr,
    into_csr_with_limit
);
