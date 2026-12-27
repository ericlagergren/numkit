//! Check logical dimensions before zipping. The upstream iterators pair
//! corresponding coordinates even when the storage strides differ.
use numkit::ConversionError;

use crate::{CheckedArray, DotElement, Error};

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

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array, ArrayBase, Data, Dimension};

    use super::{CheckedArray, ConversionError, DotElement, Error, check_shape, dot, zip};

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
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Dim, Matrix, Scalar, Storage};

    use super::{CheckedArray, ConversionError, DotElement, Error, check_shape, dot, zip};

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
}
