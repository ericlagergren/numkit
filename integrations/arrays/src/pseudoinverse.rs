//! Exact Moore–Penrose inversion and minimum-norm least squares.
use numkit::Rational;

use crate::SolveError;

/// The exact Moore–Penrose inverse and rank of a matrix.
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
    /// Minimum sum of squared residual magnitudes, always real.
    pub residual_sum_squares: Rational,
    /// Exact rank of the design matrix.
    pub rank: usize,
}

/// Compute the Moore–Penrose inverse of a matrix of [`Rational`] or
/// `Complex<Rational>` entries. Complex orthogonality uses the Hermitian
/// inner product. The rank is over the input field.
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

/// Solve rectangular least-squares problems of any rank over [`Rational`]
/// or `Complex<Rational>`. Responses use the same scalar type.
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
    use core::{
        fmt::Debug,
        ops::{AddAssign, Index, SubAssign},
    };

    use numkit::Complex;

    use super::{MinimumNormFit, Pseudoinverse, Rational as Q, SolveError};

    // Both fields use positive real denominators. Keep products by
    // reference in the real kernel even for large rational entries.
    pub(super) trait Scalar:
        Clone + Debug + PartialEq + AddAssign + SubAssign + 'static
    {
        const ZERO: Self;
        fn product(&self, rhs: &Self) -> Self;
        fn squared(&self) -> Q;
        fn conjugate(&mut self);
        fn divide(&mut self, denominator: &Q);
    }

    impl Scalar for Q {
        const ZERO: Self = Q::ZERO;

        fn product(&self, rhs: &Self) -> Self {
            self * rhs
        }
        fn squared(&self) -> Q {
            self * self
        }
        fn conjugate(&mut self) {}
        fn divide(&mut self, denominator: &Q) {
            *self = &*self / denominator;
        }
    }

    impl Scalar for Complex<Q> {
        const ZERO: Self = Self::new(Q::ZERO, Q::ZERO);

        fn product(&self, rhs: &Self) -> Self {
            self * rhs
        }
        fn squared(&self) -> Q {
            self.norm_sqr()
        }
        fn conjugate(&mut self) {
            self.im = -&self.im;
        }
        fn divide(&mut self, denominator: &Q) {
            self.re = &self.re / denominator;
            self.im = &self.im / denominator;
        }
    }

    fn workspace<T>(len: usize) -> Result<Vec<T>, SolveError> {
        let mut values = Vec::new();
        values
            .try_reserve_exact(len)
            .map_err(|_| SolveError::Capacity)?;
        Ok(values)
    }

    // Greville's column recursion. Orient the input so the number of
    // updates is min(rows, columns). Store P in row-major order.
    fn decompose<T: Scalar>(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = T>,
    ) -> Result<(Vec<T>, usize), SolveError> {
        let (long, short) = (rows.max(columns), rows.min(columns));
        if short == 0 {
            return Ok((Vec::new(), 0));
        }
        let mut p = workspace::<T>(long.checked_mul(short).ok_or(SolveError::Capacity)?)?;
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
                let mut sum = T::ZERO;
                for (i, x) in row.iter().enumerate() {
                    sum += x.product(entry(i, k));
                }
                d.push(sum);
            }
            c.clear();
            for i in 0..long {
                let mut residual = entry(i, k).clone();
                for (j, x) in d.iter().enumerate() {
                    residual -= entry(i, j).product(x);
                }
                c.push(residual);
            }

            // Reuse c for the new last row bᴴ. Both denominators are
            // strictly positive in their respective branches.
            let denominator = if c.iter().any(|x| x != &T::ZERO) {
                rank += 1;
                // bᴴ = cᴴ / (cᴴ c).
                for x in &mut c {
                    x.conjugate();
                }
                c.iter().fold(Q::ZERO, |s, x| s + x.squared())
            } else {
                // Dependent column, bᴴ = dᴴ P / (1 + dᴴ d).
                for (row, x) in p.chunks_exact(long).zip(&d) {
                    let mut adjoint = x.clone();
                    adjoint.conjugate();
                    for (v, y) in c.iter_mut().zip(row) {
                        *v += adjoint.product(y);
                    }
                }
                d.iter().fold(Q::ONE, |s, x| s + x.squared())
            };
            for x in &mut c {
                x.divide(&denominator);
            }
            // [A a]⁺ = [P − d bᴴ; bᴴ].
            for (row, x) in p.chunks_exact_mut(long).zip(&d) {
                for (v, y) in row.iter_mut().zip(&c) {
                    *v -= x.product(y);
                }
            }
            p.append(&mut c);
        }
        Ok((p, rank))
    }

    pub(super) fn inverse<T: Scalar, M>(
        shape: (usize, usize),
        matrix: &impl Index<(usize, usize), Output = T>,
        output: impl FnOnce(Vec<T>) -> Result<M, SolveError>,
    ) -> Result<Pseudoinverse<M>, SolveError> {
        let (mut data, rank) = decompose(shape, matrix)?;
        let (rows, columns) = shape;
        // For wide inputs (Aᵀ)⁺ = (A⁺)ᵀ is already in the desired
        // storage order. Otherwise move the entries by column.
        if rows >= columns && !data.is_empty() {
            let mut ordered = workspace(data.len())?;
            for j in 0..rows {
                for row in data.chunks_exact_mut(rows) {
                    ordered.push(core::mem::replace(&mut row[j], T::ZERO));
                }
            }
            data = ordered;
        }
        Ok(Pseudoinverse {
            matrix: output(data)?,
            rank,
        })
    }

    pub(super) fn fit<T: Scalar, V>(
        (rows, columns): (usize, usize),
        matrix: &impl Index<(usize, usize), Output = T>,
        rhs: &impl Index<usize, Output = T>,
        len: usize,
        output: impl FnOnce(Vec<T>) -> V,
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
            let mut value = T::ZERO;
            for j in 0..rows {
                let index = if rows < columns {
                    j * columns + i
                } else {
                    i * rows + j
                };
                value += data[index].product(&rhs[j]);
            }
            x.push(value);
        }
        let mut residual_sum_squares = Q::ZERO;
        for i in 0..rows {
            let mut r = rhs[i].clone();
            for (j, v) in x.iter().enumerate() {
                r -= matrix[(i, j)].product(v);
            }
            residual_sum_squares += r.squared();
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
        ExactMinimumNorm, ExactPseudoinverse, MinimumNormFit, Pseudoinverse, SolveError, kernel,
    };

    impl<T: kernel::Scalar, S: Data<Elem = T>> ExactPseudoinverse for ArrayBase<S, Ix2> {
        type Output = Array2<T>;
        fn exact_pseudoinverse(&self) -> Result<Pseudoinverse<Self::Output>, SolveError> {
            kernel::inverse(self.dim(), self, |v| {
                Array2::from_shape_vec((self.ncols(), self.nrows()).f(), v)
                    .map_err(|_| SolveError::Capacity)
            })
        }
    }
    impl<T: kernel::Scalar, S: Data<Elem = T>, B: Data<Elem = T>>
        ExactMinimumNorm<ArrayBase<B, Ix1>> for ArrayBase<S, Ix2>
    {
        type Coefficients = Array1<T>;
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
        ExactMinimumNorm, ExactPseudoinverse, MinimumNormFit, Pseudoinverse, SolveError, kernel,
    };

    impl<T: kernel::Scalar, R: Dim, C: Dim, S: Storage<T, R, C>> ExactPseudoinverse
        for Matrix<T, R, C, S>
    {
        type Output = DMatrix<T>;
        fn exact_pseudoinverse(&self) -> Result<Pseudoinverse<Self::Output>, SolveError> {
            kernel::inverse(self.shape(), self, |v| {
                Ok(DMatrix::from_vec(self.ncols(), self.nrows(), v))
            })
        }
    }
    impl<T: kernel::Scalar, R: Dim, C: Dim, S: Storage<T, R, C>, N: Dim, B: Storage<T, N, U1>>
        ExactMinimumNorm<Vector<T, N, B>> for Matrix<T, R, C, S>
    {
        type Coefficients = DVector<T>;
        fn exact_minimum_norm(
            &self,
            rhs: &Vector<T, N, B>,
        ) -> Result<MinimumNormFit<Self::Coefficients>, SolveError> {
            kernel::fit(self.shape(), self, rhs, rhs.len(), DVector::from_vec)
        }
    }
}
