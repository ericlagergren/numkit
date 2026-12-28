//! Exact Moore–Penrose inversion and minimum-norm least squares.
use numkit::Rational;

use crate::SolveError;

/// The rational Moore–Penrose inverse and rank of a matrix.
#[derive(Debug, Clone, PartialEq)]
pub struct Pseudoinverse<M> {
    /// Owned column-major matrix A⁺, with the input dimensions exchanged.
    pub matrix: M,
    /// Exact dimension of the input's column space.
    pub rank: usize,
}

/// Result of minimizing the residual and then the coefficient norm.
#[derive(Debug, Clone, PartialEq)]
pub struct MinimumNormFit<V> {
    /// Unique minimum-Euclidean-norm least-squares coefficients.
    pub coefficients: V,
    /// Minimum squared Euclidean distance between Ax and the response.
    pub residual_sum_squares: Rational,
    /// Exact rank of the design matrix.
    pub rank: usize,
}

/// Compute the Moore–Penrose inverse of a matrix of [`Rational`] entries.
pub trait ExactPseudoinverse {
    /// Owned matrix in the input array library.
    type Output;

    /// Return A⁺ and rank for any shape, including empty dimensions
    /// and rank-deficient matrices. The zero matrix has a zero pseudoinverse
    /// with the dimensions exchanged. The algorithm uses exact
    /// arithmetic, so no numerical rank cutoff is needed.
    ///
    /// # Errors
    ///
    /// Returns [`SolveError::Capacity`] if the dense workspace or
    /// output shape cannot be represented or reserved.
    fn exact_pseudoinverse(&self) -> Result<Pseudoinverse<Self::Output>, SolveError>;
}

/// Solve rectangular least-squares problems of any rank over [`Rational`].
pub trait ExactMinimumNorm<Rhs> {
    /// Owned vector in the input array library.
    type Coefficients;

    /// Find x = A⁺b. Among all minimizers of ‖Ax − b‖ this solution
    /// uniquely minimizes ‖x‖. Use the design as supplied, with no
    /// implicit intercept. An empty set of rows gives zero coefficients.
    ///
    /// # Errors
    ///
    /// Returns [`SolveError::Length`] if the response length differs
    /// from the row count, or [`SolveError::Capacity`] on a dense
    /// workspace allocation failure.
    fn exact_minimum_norm(
        &self,
        rhs: &Rhs,
    ) -> Result<MinimumNormFit<Self::Coefficients>, SolveError>;
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod kernel {
    use core::ops::Index;

    use super::{MinimumNormFit, Pseudoinverse, Rational as Q, SolveError};

    fn workspace(len: usize) -> Result<Vec<Q>, SolveError> {
        let mut values = Vec::new();
        values
            .try_reserve_exact(len)
            .map_err(|_| SolveError::Capacity)?;
        Ok(values)
    }

    // Greville's column recursion. Orient the input so the number of
    // updates is min(rows, columns). Store P in row-major order.
    fn decompose(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Q>,
    ) -> Result<(Vec<Q>, usize), SolveError> {
        let (long, short) = (rows.max(columns), rows.min(columns));
        if short == 0 {
            return Ok((Vec::new(), 0));
        }
        let mut p = workspace(long.checked_mul(short).ok_or(SolveError::Capacity)?)?;
        let mut d = workspace(short)?;
        let mut c = workspace(long)?;
        let entry = |i, j| {
            if rows < columns {
                &matrix[(j, i)]
            } else {
                &matrix[(i, j)]
            }
        };
        let mut rank = 0;
        for k in 0..short {
            // For the next column a, d = P a and c = (I − A P)a.
            d.clear();
            for row in p.chunks_exact(long) {
                let mut sum = Q::ZERO;
                for (i, x) in row.iter().enumerate() {
                    sum += x * entry(i, k);
                }
                d.push(sum);
            }
            c.clear();
            for i in 0..long {
                let mut residual = entry(i, k).clone();
                for (j, x) in d.iter().enumerate() {
                    residual -= entry(i, j) * x;
                }
                c.push(residual);
            }

            // Reuse c for the new last row bᵀ. Both denominators are
            // strictly positive in their respective branches.
            let denominator = if c.iter().any(|x| x != &Q::ZERO) {
                rank += 1;
                c.iter().fold(Q::ZERO, |s, x| s + x * x)
            } else {
                // Dependent column, including a leading or interior zero.
                for (row, x) in p.chunks_exact(long).zip(&d) {
                    for (v, y) in c.iter_mut().zip(row) {
                        *v += x * y;
                    }
                }
                d.iter().fold(Q::ONE, |s, x| s + x * x)
            };
            for x in &mut c {
                *x = &*x / &denominator;
            }
            // [A a]⁺ = [P − d bᵀ; bᵀ].
            for (row, x) in p.chunks_exact_mut(long).zip(&d) {
                for (v, y) in row.iter_mut().zip(&c) {
                    *v -= x * y;
                }
            }
            p.append(&mut c);
        }
        Ok((p, rank))
    }

    pub(super) fn inverse<M>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Q>,
        output: impl FnOnce(Vec<Q>) -> Result<M, SolveError>,
    ) -> Result<Pseudoinverse<M>, SolveError> {
        let (mut data, rank) = decompose(shape, matrix)?;
        let (rows, columns) = shape;
        // For wide inputs (Aᵀ)⁺ = (A⁺)ᵀ is already in the desired
        // storage order. Otherwise move the entries by column.
        if rows >= columns && !data.is_empty() {
            let mut ordered = workspace(data.len())?;
            for j in 0..rows {
                for row in data.chunks_exact_mut(rows) {
                    ordered.push(core::mem::replace(&mut row[j], Q::ZERO));
                }
            }
            data = ordered;
        }
        Ok(Pseudoinverse {
            matrix: output(data)?,
            rank,
        })
    }

    pub(super) fn fit<V>(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = Q>,
        rhs: &impl Index<usize, Output = Q>,
        len: usize,
        output: impl FnOnce(Vec<Q>) -> V,
    ) -> Result<MinimumNormFit<V>, SolveError> {
        if len != rows {
            return Err(SolveError::Length {
                expected: rows,
                actual: len,
            });
        }
        let (data, rank) = decompose((rows, columns), matrix)?;
        let mut x = workspace(columns)?;
        for i in 0..columns {
            let mut value = Q::ZERO;
            for j in 0..rows {
                let index = if rows < columns {
                    j * columns + i
                } else {
                    i * rows + j
                };
                value += &data[index] * &rhs[j];
            }
            x.push(value);
        }
        let mut residual_sum_squares = Q::ZERO;
        for i in 0..rows {
            let mut r = rhs[i].clone();
            for (j, v) in x.iter().enumerate() {
                r -= &matrix[(i, j)] * v;
            }
            residual_sum_squares += &r * &r;
        }
        Ok(MinimumNormFit {
            coefficients: output(x),
            residual_sum_squares,
            rank,
        })
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, ArrayBase, Data, Ix1, Ix2, ShapeBuilder};

    use super::{
        ExactMinimumNorm, ExactPseudoinverse, MinimumNormFit, Pseudoinverse, Rational as Q,
        SolveError, kernel,
    };

    impl<S: Data<Elem = Q>> ExactPseudoinverse for ArrayBase<S, Ix2> {
        type Output = Array2<Q>;
        fn exact_pseudoinverse(&self) -> Result<Pseudoinverse<Self::Output>, SolveError> {
            kernel::inverse(self.dim(), self, |v| {
                Array2::from_shape_vec((self.ncols(), self.nrows()).f(), v)
                    .map_err(|_| SolveError::Capacity)
            })
        }
    }
    impl<S: Data<Elem = Q>, B: Data<Elem = Q>> ExactMinimumNorm<ArrayBase<B, Ix1>>
        for ArrayBase<S, Ix2>
    {
        type Coefficients = Array1<Q>;
        fn exact_minimum_norm(
            &self,
            rhs: &ArrayBase<B, Ix1>,
        ) -> Result<MinimumNormFit<Self::Coefficients>, SolveError> {
            kernel::fit(self.dim(), self, rhs, rhs.len(), Array1::from_vec)
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Dim, Matrix, Storage, U1, Vector};

    use super::{
        ExactMinimumNorm, ExactPseudoinverse, MinimumNormFit, Pseudoinverse, Rational as Q,
        SolveError, kernel,
    };

    impl<R: Dim, C: Dim, S: Storage<Q, R, C>> ExactPseudoinverse for Matrix<Q, R, C, S> {
        type Output = DMatrix<Q>;
        fn exact_pseudoinverse(&self) -> Result<Pseudoinverse<Self::Output>, SolveError> {
            kernel::inverse(self.shape(), self, |v| {
                Ok(DMatrix::from_vec(self.ncols(), self.nrows(), v))
            })
        }
    }
    impl<R: Dim, C: Dim, S: Storage<Q, R, C>, N: Dim, B: Storage<Q, N, U1>>
        ExactMinimumNorm<Vector<Q, N, B>> for Matrix<Q, R, C, S>
    {
        type Coefficients = DVector<Q>;
        fn exact_minimum_norm(
            &self,
            rhs: &Vector<Q, N, B>,
        ) -> Result<MinimumNormFit<Self::Coefficients>, SolveError> {
            kernel::fit(self.shape(), self, rhs, rhs.len(), DVector::from_vec)
        }
    }
}
