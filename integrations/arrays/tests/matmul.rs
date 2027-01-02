//! Single-rounding, exact rational references and adapter-specific storage order.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{ConversionError, Fixed32, Rational, Rounding};
use numkit_arrays::{CheckedMatMul, Error};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;
type T = Fixed32<1>;

fn reference(raw: impl Fn(usize) -> (i32, i32), k: usize) -> Rational {
    (0..k)
        .map(|p| {
            let (a, b) = raw(p);
            Rational::new(i128::from(a) * i128::from(b), 100).unwrap()
        })
        .sum()
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::Decimal;

    use super::{CheckedMatMul, ConversionError, Error, Result, Rounding, T, reference};

    #[test]
    fn strided_rectangles_and_different_output_scale() -> Result {
        let left = Array2::from_shape_fn((4, 6), |(r, c)| T::from_raw(5 * r as i32 + c as i32 - 9));
        let right =
            Array2::from_shape_fn((5, 3), |(r, c)| T::from_raw(7 * r as i32 - c as i32 - 2));
        let a = left.slice(s![..;-1, ..;2]);
        let b = right.t();
        for mode in [Rounding::Floor, Rounding::HalfEven, Rounding::Ceiling] {
            let out = a.checked_matmul(&b, |dot| dot.finish_round::<0>(mode))?;
            assert_eq!(out.dim(), (4, 5));
            for ((i, j), y) in out.indexed_iter() {
                let r = reference(|k| (a[(i, k)].raw(), b[(k, j)].raw()), 3);
                assert_eq!(Decimal::from(y.raw()), r.to_decimal_scale(0, mode)?.0);
            }
        }
        Ok(())
    }

    #[test]
    fn half_even_products_and_cancellation() -> Result {
        let a = arr2(&[[T::from_raw(5); 2], [T::MAX, -T::MAX]]);
        let b = arr2(&[[T::from_raw(1), T::MAX]; 2]);
        let out = a.checked_matmul(&b, |dot| dot.finish_round::<1>(Rounding::HalfEven))?;
        assert_eq!(out, arr2(&[[T::from_raw(1), T::MAX], [T::ZERO, T::ZERO]]));
        Ok(())
    }

    #[test]
    fn empty_shapes_and_failed_finalization() -> Result {
        let a = Array2::from_elem((2, 0), T::ZERO);
        let b = Array2::from_elem((0, 3), T::ZERO);
        let mut calls = 0;
        let out = a.checked_matmul(&b, |dot| {
            calls += 1;
            dot.finish_round::<1>(Rounding::HalfEven)
        })?;
        assert_eq!(calls, 6);
        assert_eq!(out, Array2::from_elem((2, 3), T::ZERO));
        let z = a
            .t()
            .checked_matmul(&a, |_| -> core::result::Result<T, _> { unreachable!() })?;
        assert_eq!(z.dim(), (0, 0));
        let mismatch = a.checked_matmul(&a, |_| -> core::result::Result<T, _> { unreachable!() });
        assert!(matches!(mismatch, Err(Error::Shape { .. })));
        let m = arr2(&[[T::ZERO, T::ZERO], [T::MAX, T::ZERO]]);
        let n = arr2(&[[T::MAX, T::ZERO], [T::ZERO, T::ZERO]]);
        assert_eq!(
            m.checked_matmul(&n, |dot| dot.finish_round::<1>(Rounding::HalfEven)),
            Err(Error::Element {
                index: 2,
                source: ConversionError::Range
            })
        );
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2, Matrix3x2, Vector3};
    use numkit::{Bid64, Rational32, Status};

    use super::{CheckedMatMul, ConversionError, Error, Rational, Result, Rounding, T, reference};

    #[test]
    fn stepped_view_times_static_matrix() -> Result {
        let a = DMatrix::from_fn(5, 6, |r, c| T::from_raw(7 * r as i32 - c as i32 - 2));
        let view = a.view_with_steps((0, 1), (3, 3), (1, 1));
        let b = Matrix3x2::new(-2, 3, 7, 5, -9, 12).map(T::from_raw);
        let out = view.checked_matmul(&b, |dot| dot.finish_round::<1>(Rounding::HalfEven))?;
        assert_eq!(out.shape(), (3, 2));
        for i in 0..3 {
            for j in 0..2 {
                let r = reference(|k| (view[(i, k)].raw(), b[(k, j)].raw()), 3);
                assert_eq!(
                    numkit::Decimal::new(i128::from(out[(i, j)].raw()), 1),
                    r.to_decimal_scale(1, Rounding::HalfEven)?.0
                );
            }
        }
        Ok(())
    }

    #[test]
    fn widened_rationals_and_floating_point_flags() -> Result {
        let h = Rational32::new(1, 2)?;
        let a = Matrix2::new(h, h, h, -h);
        let out = a.checked_matmul(&a, |dot| Ok(dot.into_inner()))?;
        assert_eq!(
            out,
            Matrix2::new(
                Rational::new(1, 2)?,
                Rational::ZERO,
                Rational::ZERO,
                Rational::new(1, 2)?
            )
        );

        let b = Vector3::new(Bid64::MAX, Bid64::ONE, Bid64::MAX);
        let c = Vector3::new(Bid64::MAX, Bid64::ONE, -Bid64::MAX);
        let out = b
            .transpose()
            .checked_matmul(&c, |dot| Ok(dot.finish_round(Rounding::HalfEven)))?;
        let (x, flags) = out[(0, 0)];
        assert_eq!(x, Bid64::ONE);
        assert!(!flags.intersects(Status::OVERFLOW | Status::INEXACT));
        Ok(())
    }

    #[test]
    fn output_index_is_column_major() -> Result {
        let a = DMatrix::from_element(3, 2, Bid64::ONE);
        let b = Matrix2::new(Bid64::ONE, Bid64::INFINITY, Bid64::ONE, Bid64::ONE);
        let finish = |dot: numkit::ExactDot<Bid64>| Ok(dot.finish_round(Rounding::HalfEven).0);
        assert_eq!(
            a.checked_matmul(&b, finish),
            Err(Error::Element {
                index: 3,
                source: ConversionError::NonFinite
            })
        );
        assert!(matches!(
            b.checked_matmul(&a, finish),
            Err(Error::Shape { .. })
        ));
        let empty = DMatrix::from_element(2, 0, Bid64::ZERO);
        assert_eq!(
            empty.checked_matmul(&empty.transpose(), finish)?,
            DMatrix::from_element(2, 2, Bid64::ZERO)
        );
        Ok(())
    }
}

#[cfg(feature = "ndarray")]
#[test]
fn impossible_output_size_precedes_any_finalizer_calls() {
    use ndarray::Array2;
    let left = Array2::from_elem((isize::MAX as usize, 0), T::ZERO);
    let right = Array2::from_elem((0, 3), T::ZERO);
    let err = left.checked_matmul(&right, |_| -> core::result::Result<T, _> { unreachable!() });
    assert!(matches!(err, Err(Error::Shape { .. })));
}
