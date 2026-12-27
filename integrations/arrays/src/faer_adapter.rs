//! Borrow faer matrices at logical coordinates in column-major order.
//! The scalar operations require no native faer arithmetic traits.

use faer::{Mat, MatMut, MatRef, Shape, Stride, mat::AsMatRef};
use numkit::ConversionError;

use crate::{CheckedArray, CheckedMatMul, DotElement, Error};

fn shape<T>(a: MatRef<'_, T>, b: MatRef<'_, T>) -> Error {
    Error::Shape {
        left: vec![a.nrows(), a.ncols()],
        right: vec![b.nrows(), b.ncols()],
    }
}

// Both pairwise operations and matrix products have a.nrows() × b.ncols()
// outputs after validating the operands. Reserve and initialize the matrix
// before calling user code. Errors drop it, including any completed columns.
fn output<T, U: Default>(
    a: MatRef<'_, T>,
    b: MatRef<'_, T>,
    mut entry: impl FnMut(usize, usize) -> Result<U, ConversionError>,
) -> Result<Mat<U>, Error> {
    let (rows, cols) = (a.nrows(), b.ncols());
    // faer 0.24.4 divides by the element size to align its columns.
    if size_of::<U>() == 0 || rows.max(cols) > isize::MAX as usize {
        return Err(shape(a, b));
    }
    let mut out = Mat::new();
    out.try_reserve(rows, cols).map_err(|_| shape(a, b))?;
    out.resize_with(rows, cols, |_, _| U::default());
    for j in 0..cols {
        for i in 0..rows {
            out[(i, j)] = entry(i, j).map_err(|source| Error::Element {
                index: j * rows + i,
                source,
            })?;
        }
    }
    Ok(out)
}

fn dot<T: DotElement>(a: MatRef<'_, T>, b: MatRef<'_, T>) -> Result<T::Accumulator, Error> {
    if a.shape() != b.shape() || a.nrows().checked_mul(a.ncols()).is_none() {
        return Err(shape(a, b));
    }
    let mut state = T::Accumulator::default();
    if a.nrows() != 0 {
        for j in 0..a.ncols() {
            for i in 0..a.nrows() {
                T::add_product(&mut state, &a[(i, j)], &b[(i, j)]).map_err(|source| {
                    Error::Element {
                        index: j * a.nrows() + i,
                        source,
                    }
                })?;
            }
        }
    }
    Ok(state)
}

// Use the public matrix types for the left operand. Erase shape and stride
// types at the adapter boundary, preserving actual dimensions and strides.
macro_rules! adapter {
    ($matrix:ty, $t:ident, $r:ident, $c:ident $(, $stride:ident)*) => {
        impl<$t: Default, $r: Shape, $c: Shape, $($stride: Stride,)* B: AsMatRef<T = $t>> CheckedArray<B> for $matrix
        {
            type Item = $t;
            type Output = Mat<$t>;

            fn checked_zip(
                &self,
                rhs: &B,
                mut op: impl FnMut(&$t, &$t) -> Result<$t, ConversionError>,
            ) -> Result<Mat<$t>, Error> {
                let a = self.as_mat_ref().as_dyn();
                let b = rhs.as_mat_ref().as_dyn();
                if a.shape() != b.shape() {
                    return Err(shape(a, b));
                }
                output(a, b, |i, j| op(&a[(i, j)], &b[(i, j)]))
            }

            fn exact_dot(&self, rhs: &B) -> Result<<$t as DotElement>::Accumulator, Error>
            where $t: DotElement {
                dot(self.as_mat_ref().as_dyn(), rhs.as_mat_ref().as_dyn())
            }
        }

        impl<$t: DotElement, $r: Shape, $c: Shape, $($stride: Stride,)* B: AsMatRef<T = $t>, U: Default>
            CheckedMatMul<B, U> for $matrix
        {
            type Item = $t;
            type Output = Mat<U>;

            fn checked_matmul(
                &self,
                rhs: &B,
                mut finish: impl FnMut($t::Accumulator) -> Result<U, ConversionError>,
            ) -> Result<Mat<U>, Error> {
                let a = self.as_mat_ref().as_dyn();
                let b = rhs.as_mat_ref().as_dyn();
                if a.ncols() != b.nrows() {
                    return Err(shape(a, b));
                }
                output(a, b, |i, j| {
                    let mut state = $t::Accumulator::default();
                    for k in 0..a.ncols() {
                        $t::add_product(&mut state, &a[(i, k)], &b[(k, j)])?;
                    }
                    finish(state)
                })
            }
        }
    };
}

adapter!(Mat<T, R, C>, T, R, C);
adapter!(MatRef<'_, T, R, C, RS, CS>, T, R, C, RS, CS);
adapter!(MatMut<'_, T, R, C, RS, CS>, T, R, C, RS, CS);
