//! Check logical dimensions before zipping. The upstream iterators pair
//! corresponding coordinates even when the storage strides differ.
use numkit::{ConversionError, Rational, RationalDot};

use crate::{CheckedArray, CheckedGemm, CheckedMatMul, DotElement, Error, GemmElement};

fn check_shape(left: &[usize], right: &[usize]) -> Result<(), Error> {
    if left == right {
        Ok(())
    } else {
        Err(Error::Shape {
            left: left.to_vec(),
            right: right.to_vec(),
        })
    }
}

fn zip<'a, T: 'a>(
    left: impl Iterator<Item = &'a T>,
    right: impl Iterator<Item = &'a T>,
    mut op: impl FnMut(&T, &T) -> Result<T, ConversionError>,
) -> Result<Vec<T>, Error> {
    left.zip(right)
        .enumerate()
        .map(|(index, (a, b))| op(a, b).map_err(|source| Error::Element { index, source }))
        .collect()
}

fn dot<'a, T: DotElement + 'a>(
    left: impl Iterator<Item = &'a T>,
    right: impl Iterator<Item = &'a T>,
) -> Result<T::Accumulator, Error> {
    let mut state = T::Accumulator::default();
    for (index, (a, b)) in left.zip(right).enumerate() {
        T::add_product(&mut state, a, b).map_err(|source| Error::Element { index, source })?;
    }
    Ok(state)
}

/// Keep the scalar multipliers and addend exact until finalization.
fn scaled_entry<'a, T: GemmElement + 'a>(
    alpha: &Rational,
    pairs: impl Iterator<Item = (&'a T, &'a T)>,
    beta: &Rational,
    c: &T,
) -> Result<Rational, ConversionError> {
    let mut sum = RationalDot::default();
    for (x, y) in pairs {
        sum.add_product(&x.gemm_value()?, &y.gemm_value()?)?;
    }
    Ok(alpha * sum.into_inner() + beta * c.gemm_value()?)
}

// Allocate only the result and keep one exact accumulator live at a
// time. In particular, m × 0 and 0 × n can have a result much larger
// than either operand. Check its capacity before calling any user code.
fn product<A: Default, U>(
    left: [usize; 2],
    right: [usize; 2],
    mut accumulate: impl FnMut(usize, &mut A) -> Result<(), ConversionError>,
    mut finish: impl FnMut(A) -> Result<U, ConversionError>,
) -> Result<Vec<U>, Error> {
    let shape = || Error::Shape {
        left: left.to_vec(),
        right: right.to_vec(),
    };
    if left[1] != right[0] {
        return Err(shape());
    }
    let len = left[0]
        .checked_mul(right[1])
        .filter(|&n| n <= isize::MAX as usize)
        .ok_or_else(shape)?;
    let mut values = Vec::new();
    values.try_reserve_exact(len).map_err(|_| shape())?;
    for index in 0..len {
        let mut state = A::default();
        let value = accumulate(index, &mut state)
            .and_then(|()| finish(state))
            .map_err(|source| Error::Element { index, source })?;
        values.push(value);
    }
    Ok(values)
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array, Array2, ArrayBase, Data, Dimension, Ix2};

    use super::{
        CheckedArray, CheckedGemm, CheckedMatMul, ConversionError, DotElement, Error, GemmElement,
        Rational, check_shape, dot, product, scaled_entry, zip,
    };

    impl<T, L: Data<Elem = T>, R: Data<Elem = T>, D: Dimension, E: Dimension>
        CheckedArray<ArrayBase<R, E>> for ArrayBase<L, D>
    {
        type Item = T;
        type Output = Array<T, D>;

        fn checked_zip(
            &self,
            rhs: &ArrayBase<R, E>,
            op: impl FnMut(&T, &T) -> Result<T, ConversionError>,
        ) -> Result<Self::Output, Error> {
            check_shape(self.shape(), rhs.shape())?;
            let values = zip(self.iter(), rhs.iter(), op)?;
            Array::from_shape_vec(self.raw_dim(), values).map_err(|_| Error::Shape {
                left: self.shape().to_vec(),
                right: rhs.shape().to_vec(),
            })
        }

        fn exact_dot(&self, rhs: &ArrayBase<R, E>) -> Result<T::Accumulator, Error>
        where
            T: DotElement,
        {
            check_shape(self.shape(), rhs.shape())?;
            dot(self.iter(), rhs.iter())
        }
    }

    impl<T: GemmElement, U, L: Data<Elem = T>, R: Data<Elem = T>, C: Data<Elem = T>>
        CheckedGemm<ArrayBase<R, Ix2>, ArrayBase<C, Ix2>, U> for ArrayBase<L, Ix2>
    {
        type Output = Array2<U>;
        fn checked_gemm(
            &self,
            alpha: &Rational,
            rhs: &ArrayBase<R, Ix2>,
            beta: &Rational,
            c: &ArrayBase<C, Ix2>,
            finish: impl FnMut(Rational) -> Result<U, ConversionError>,
        ) -> Result<Self::Output, Error> {
            let (rows, cols) = (self.nrows(), rhs.ncols());
            check_shape(&[rows, cols], c.shape())?;
            let values = product(
                [rows, self.ncols()],
                [rhs.nrows(), cols],
                |index, state: &mut Rational| {
                    let (i, j) = (index / cols, index % cols);
                    let pairs = (0..self.ncols()).map(|k| (&self[(i, k)], &rhs[(k, j)]));
                    *state = scaled_entry(alpha, pairs, beta, &c[(i, j)])?;
                    Ok(())
                },
                finish,
            )?;
            Array2::from_shape_vec((rows, cols), values).map_err(|_| Error::Shape {
                left: self.shape().to_vec(),
                right: rhs.shape().to_vec(),
            })
        }
    }

    impl<T: DotElement, U, L: Data<Elem = T>, R: Data<Elem = T>> CheckedMatMul<ArrayBase<R, Ix2>, U>
        for ArrayBase<L, Ix2>
    {
        type Item = T;
        type Output = Array2<U>;

        fn checked_matmul(
            &self,
            rhs: &ArrayBase<R, Ix2>,
            finish: impl FnMut(T::Accumulator) -> Result<U, ConversionError>,
        ) -> Result<Self::Output, Error> {
            let (rows, cols) = (self.nrows(), rhs.ncols());
            let values = product(
                [rows, self.ncols()],
                [rhs.nrows(), cols],
                |index, state| {
                    let (i, j) = (index / cols, index % cols);
                    for k in 0..self.ncols() {
                        T::add_product(state, &self[(i, k)], &rhs[(k, j)])?;
                    }
                    Ok(())
                },
                finish,
            )?;
            Array2::from_shape_vec((rows, cols), values).map_err(|_| Error::Shape {
                left: self.shape().to_vec(),
                right: rhs.shape().to_vec(),
            })
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Scalar, Storage};

    use super::{
        CheckedArray, CheckedGemm, CheckedMatMul, ConversionError, DotElement, Error, GemmElement,
        Rational, check_shape, dot, product, scaled_entry, zip,
    };

    impl<T: Scalar, R: Dim, C: Dim, L: Storage<T, R, C>, U: Dim, V: Dim, S: Storage<T, U, V>>
        CheckedArray<Matrix<T, U, V, S>> for Matrix<T, R, C, L>
    {
        type Item = T;
        type Output = DMatrix<T>;

        fn checked_zip(
            &self,
            rhs: &Matrix<T, U, V, S>,
            op: impl FnMut(&T, &T) -> Result<T, ConversionError>,
        ) -> Result<DMatrix<T>, Error> {
            check_shape(&[self.nrows(), self.ncols()], &[rhs.nrows(), rhs.ncols()])?;
            let values = zip(self.iter(), rhs.iter(), op)?;
            Ok(DMatrix::from_vec(self.nrows(), self.ncols(), values))
        }

        fn exact_dot(&self, rhs: &Matrix<T, U, V, S>) -> Result<T::Accumulator, Error>
        where
            T: DotElement,
        {
            check_shape(&[self.nrows(), self.ncols()], &[rhs.nrows(), rhs.ncols()])?;
            dot(self.iter(), rhs.iter())
        }
    }

    impl<
        T: Scalar + GemmElement,
        U: Scalar,
        R: Dim,
        C: Dim,
        L: Storage<T, R, C>,
        M: Dim,
        N: Dim,
        S: Storage<T, M, N>,
        P: Dim,
        Q: Dim,
        D: Storage<T, P, Q>,
    > CheckedGemm<Matrix<T, M, N, S>, Matrix<T, P, Q, D>, U> for Matrix<T, R, C, L>
    {
        type Output = DMatrix<U>;
        fn checked_gemm(
            &self,
            alpha: &Rational,
            rhs: &Matrix<T, M, N, S>,
            beta: &Rational,
            c: &Matrix<T, P, Q, D>,
            finish: impl FnMut(Rational) -> Result<U, ConversionError>,
        ) -> Result<Self::Output, Error> {
            let (rows, cols) = (self.nrows(), rhs.ncols());
            check_shape(&[rows, cols], &[c.nrows(), c.ncols()])?;
            let values = product(
                [rows, self.ncols()],
                [rhs.nrows(), cols],
                |index, state: &mut Rational| {
                    let (i, j) = (index % rows, index / rows);
                    let pairs = (0..self.ncols()).map(|k| (&self[(i, k)], &rhs[(k, j)]));
                    *state = scaled_entry(alpha, pairs, beta, &c[(i, j)])?;
                    Ok(())
                },
                finish,
            )?;
            Ok(DMatrix::from_vec(rows, cols, values))
        }
    }

    impl<
        T: Scalar + DotElement,
        U: Scalar,
        R: Dim,
        C: Dim,
        L: Storage<T, R, C>,
        M: Dim,
        N: Dim,
        S: Storage<T, M, N>,
    > CheckedMatMul<Matrix<T, M, N, S>, U> for Matrix<T, R, C, L>
    {
        type Item = T;
        type Output = DMatrix<U>;

        fn checked_matmul(
            &self,
            rhs: &Matrix<T, M, N, S>,
            finish: impl FnMut(T::Accumulator) -> Result<U, ConversionError>,
        ) -> Result<Self::Output, Error> {
            let (rows, cols) = (self.nrows(), rhs.ncols());
            let values = product(
                [rows, self.ncols()],
                [rhs.nrows(), cols],
                |index, state| {
                    let (i, j) = (index % rows, index / rows);
                    for k in 0..self.ncols() {
                        T::add_product(state, &self[(i, k)], &rhs[(k, j)])?;
                    }
                    Ok(())
                },
                finish,
            )?;
            Ok(DMatrix::from_vec(rows, cols, values))
        }
    }
}
