//! Rank factorizations and right nullspaces over the rationals.
use crate::SolveError;

/// Exact rank factorization A = C F with the original pivot columns C.
///
/// The columns of C form a basis for the column space of A. The rows
/// of F form a basis for the row space of A. Both matrices are owned,
/// with column-major storage. The right nullspace basis is computed
/// only when requested.
#[derive(Debug, Clone, PartialEq)]
pub struct RankFactorization<M> {
    columns: M,
    coordinates: M,
    pivots: Vec<usize>,
}

impl<M> RankFactorization<M> {
    /// Number of independent columns of the input.
    pub fn rank(&self) -> usize {
        self.pivots.len()
    }

    /// Strictly increasing zero-based indices into the original columns.
    pub fn pivot_columns(&self) -> &[usize] {
        &self.pivots
    }

    /// Original pivot columns C, of shape (input rows, rank).
    pub fn columns(&self) -> &M {
        &self.columns
    }

    /// Coordinates F of each input column in the basis C.
    /// These are the nonzero rows of the reduced row echelon form,
    /// of shape (rank, input columns). The pivot columns form an identity.
    pub fn coordinates(&self) -> &M {
        &self.coordinates
    }
}

/// Exact rectangular rank factorization for `Rational` matrices.
pub trait ExactRankFactorization {
    /// Owned matrix in the same array library.
    type Output;

    /// Compute A = C F using exact row operations and left-to-right
    /// pivots. Rank-deficient and empty inputs are accepted.
    ///
    /// # Errors
    ///
    /// Returns [`SolveError::Capacity`] if the dense working storage
    /// or output shapes cannot be represented or reserved.
    fn exact_rank_factorization(&self) -> Result<RankFactorization<Self::Output>, SolveError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use numkit::Rational as Q;

    use super::{RankFactorization, SolveError};

    fn workspace<T>(rows: usize, cols: usize) -> Result<Vec<T>, SolveError> {
        let len = rows.checked_mul(cols).ok_or(SolveError::Capacity)?;
        let mut data = Vec::new();
        data.try_reserve_exact(len)
            .map_err(|_| SolveError::Capacity)?;
        Ok(data)
    }

    // Reduce a row-major copy. In each pivot search, rows below the
    // previous pivots are zero in every earlier column (even skipped
    // ones). Swap only the trailing portions and preserve pivot order.
    fn reduce(a: &mut [Q], m: usize, n: usize, pivots: &mut Vec<usize>) {
        for j in 0..n {
            let r = pivots.len();
            if r == m {
                break;
            }
            let Some(index) = (r..m).find(|&i| a[i * n + j] != Q::ZERO) else {
                continue;
            };
            let start = r * n;
            if index != r {
                for k in j..n {
                    a.swap(start + k, index * n + k);
                }
            }
            let divisor = core::mem::replace(&mut a[start + j], Q::ONE);
            if divisor != Q::ONE {
                for x in &mut a[start + j + 1..start + n] {
                    *x = &*x / &divisor;
                }
            }
            for i in 0..m {
                let pos = i * n + j;
                if i == r || a[pos] == Q::ZERO {
                    continue;
                }
                let factor = core::mem::replace(&mut a[pos], Q::ZERO);
                for k in j + 1..n {
                    let delta = &factor * &a[start + k];
                    a[i * n + k] -= delta;
                }
            }
            pivots.push(j);
        }
    }

    pub(super) fn factor<M>(
        (m, n): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Q>,
        output: impl Fn(usize, usize, Vec<Q>) -> Result<M, SolveError>,
    ) -> Result<RankFactorization<M>, SolveError> {
        // Avoid traversing an arbitrarily long axis with no entries.
        if m == 0 || n == 0 {
            return Ok(RankFactorization {
                columns: output(m, 0, Vec::new())?,
                coordinates: output(0, n, Vec::new())?,
                pivots: Vec::new(),
            });
        }
        let mut a = workspace(m, n)?;
        for i in 0..m {
            for j in 0..n {
                a.push(matrix[(i, j)].clone());
            }
        }
        let mut pivots = workspace(1, m.min(n))?;
        reduce(&mut a, m, n, &mut pivots);
        let r = pivots.len();
        let mut columns = workspace(m, r)?;
        for &j in &pivots {
            for i in 0..m {
                columns.push(matrix[(i, j)].clone());
            }
        }
        let mut coordinates = workspace(r, n)?;
        for j in 0..n {
            for i in 0..r {
                coordinates.push(core::mem::replace(&mut a[i * n + j], Q::ZERO));
            }
        }
        Ok(RankFactorization {
            columns: output(m, r, columns)?,
            coordinates: output(r, n, coordinates)?,
            pivots,
        })
    }

    // One free coordinate at a time. F[:, pivots] is the identity.
    pub(super) fn nullspace(
        f: &impl Index<(usize, usize), Output = Q>,
        pivots: &[usize],
        n: usize,
    ) -> Result<Vec<Q>, SolveError> {
        let mut basis = workspace(n, n - pivots.len())?;
        let mut pivot = 0;
        for j in 0..n {
            if pivots.get(pivot) == Some(&j) {
                pivot += 1;
                continue;
            }
            let start = basis.len();
            basis.resize(start + n, Q::ZERO);
            basis[start + j] = Q::ONE;
            for (i, &p) in pivots.iter().enumerate() {
                basis[start + p] = -&f[(i, j)];
            }
        }
        Ok(basis)
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, ArrayBase, Data, Ix2, ShapeBuilder};
    use numkit::Rational as Q;

    use super::{ExactRankFactorization, RankFactorization, SolveError, kernel};

    fn matrix(m: usize, n: usize, data: Vec<Q>) -> Result<Array2<Q>, SolveError> {
        Array2::from_shape_vec((m, n).f(), data).map_err(|_| SolveError::Capacity)
    }

    impl<S: Data<Elem = Q>> ExactRankFactorization for ArrayBase<S, Ix2> {
        type Output = Array2<Q>;

        fn exact_rank_factorization(&self) -> Result<RankFactorization<Self::Output>, SolveError> {
            kernel::factor(self.dim(), self, matrix)
        }
    }

    impl RankFactorization<Array2<Q>> {
        /// Return a column basis of the right nullspace. For n input
        /// columns and rank r, the n × (n − r) result has an identity
        /// on the free rows in increasing input-column order.
        ///
        /// # Errors
        ///
        /// Returns [`SolveError::Capacity`] if the dense basis cannot
        /// be represented or reserved.
        pub fn right_nullspace(&self) -> Result<Array2<Q>, SolveError> {
            let n = self.coordinates.ncols();
            matrix(
                n,
                n - self.rank(),
                kernel::nullspace(&self.coordinates, &self.pivots, n)?,
            )
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Storage};
    use numkit::Rational as Q;

    use super::{ExactRankFactorization, RankFactorization, SolveError, kernel};

    impl<R: Dim, C: Dim, S: Storage<Q, R, C>> ExactRankFactorization for Matrix<Q, R, C, S> {
        type Output = DMatrix<Q>;

        fn exact_rank_factorization(&self) -> Result<RankFactorization<Self::Output>, SolveError> {
            kernel::factor(self.shape(), self, |m, n, data| {
                Ok(DMatrix::from_vec(m, n, data))
            })
        }
    }

    impl RankFactorization<DMatrix<Q>> {
        /// Return a column basis of the right nullspace. For n input
        /// columns and rank r, the n × (n − r) result has an identity
        /// on the free rows in increasing input-column order.
        ///
        /// # Errors
        ///
        /// Returns [`SolveError::Capacity`] if the dense basis cannot
        /// be represented or reserved.
        pub fn right_nullspace(&self) -> Result<DMatrix<Q>, SolveError> {
            let n = self.coordinates.ncols();
            Ok(DMatrix::from_vec(
                n,
                n - self.rank(),
                kernel::nullspace(&self.coordinates, &self.pivots, n)?,
            ))
        }
    }
}
