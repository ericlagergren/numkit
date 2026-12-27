//! Products with exact rational scales and a final conversion.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{ConversionError, Rational as Q};
use numkit_arrays::{CheckedGemm, Error};

type Test = Result<(), Box<dyn std::error::Error>>;

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::{Bid64, Decimal, Fixed32, Rounding};

    use super::{CheckedGemm, ConversionError, Error, Q, Test};

    #[test]
    fn scales_and_strides() -> Test {
        type F = Fixed32<1>;
        let a = Array2::from_shape_fn((3, 8), |(i, k)| F::from_raw((i * 8 + k) as i32 - 9));
        let left = a.slice(s![..;-1, ..;2]);
        let b = Array2::from_shape_fn((5, 4), |(j, k)| F::from_raw((j * 5 + k) as i32 - 10));
        let rhs = b.t();
        let c = Array2::from_shape_fn((5, 3), |(j, i)| F::from_raw((j * 3 + i) as i32 - 5));
        let addend = c.t();
        for mode in [Rounding::Floor, Rounding::Ceiling, Rounding::HalfEven] {
            let mut calls = 0;
            let out = left.checked_gemm(&Q::new(2, 3)?, &rhs, &Q::new(-3, 5)?, &addend, |x| {
                calls += 1;
                Ok(x.to_decimal_scale(2, mode)?.0)
            })?;
            assert_eq!(calls, 15);
            assert!(out.is_standard_layout());
            for ((i, j), value) in out.indexed_iter() {
                let dot: i128 = (0..4)
                    .map(|k| i128::from(left[(i, k)].raw()) * i128::from(rhs[(k, j)].raw()))
                    .sum();
                let z = Q::new(dot - 9 * i128::from(addend[(i, j)].raw()), 150)?;
                assert_eq!(value, &z.to_decimal_scale(2, mode)?.0);
            }
        }
        Ok(())
    }

    #[test]
    fn round_only_after_adding_c() -> Test {
        let a = arr2(&[[Decimal::new(5, 1)]]);
        let b = arr2(&[[Decimal::new(1, 1)]]);
        // Rounding both 0.05 contributions separately to tenths would give zero.
        let out = a.checked_gemm(&Q::ONE, &b, &Q::new(1, 2)?, &b, |x| {
            Ok(x.to_decimal_scale(1, Rounding::HalfEven)?.0)
        })?;
        assert_eq!(out, b);
        Ok(())
    }

    #[test]
    fn shape_precedes_input_errors_and_zero_scales_still_validate() -> Test {
        let a = Array2::from_elem((2, 1), Bid64::ZERO);
        let b = Array2::from_elem((1, 3), Bid64::ONE);
        let mut c = Array2::from_elem((2, 3), Bid64::ZERO);
        c[(1, 0)] = Bid64::NAN;
        assert!(matches!(
            a.checked_gemm(&Q::ZERO, &b, &Q::ZERO, &c.t(), Ok),
            Err(Error::Shape { .. })
        ));
        assert!(matches!(
            a.checked_gemm(&Q::ZERO, &b.t(), &Q::ZERO, &a, Ok),
            Err(Error::Shape { .. })
        ));
        assert_eq!(
            a.checked_gemm(&Q::ZERO, &b, &Q::ZERO, &c, Ok),
            Err(Error::Element {
                index: 3,
                source: ConversionError::NonFinite
            })
        );
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix2, RowVector2, Vector2};
    use numkit::{Fixed32, Rational32};

    use super::{CheckedGemm, ConversionError, Error, Q, Test};

    #[test]
    fn exact_cancellation_after_overflow_and_aliasing() -> Test {
        type F = Fixed32<0>;
        let row = RowVector2::new(F::MAX, F::MAX);
        let column = Vector2::new(F::MAX, F::MAX);
        let c = DMatrix::from_element(1, 1, F::MAX);
        let scale = Q::from_integer(-2 * i128::from(i32::MAX));
        let out = row.checked_gemm(&Q::ONE, &column, &scale, &c, Ok)?;
        assert_eq!(out[(0, 0)], Q::ZERO);
        let a = Matrix2::new(1, 2, 3, 4).map(Q::from_integer);
        let z = a.checked_gemm(&Q::ONE, &a, &-Q::ONE, &a, Ok)?;
        assert_eq!(z, Matrix2::new(6, 8, 12, 18).map(Q::from_integer));
        Ok(())
    }

    #[test]
    fn strided_c_empty_inner_dimension_and_column_order() -> Test {
        let left = DMatrix::from_element(2, 0, Rational32::ZERO);
        let right = DMatrix::from_element(0, 3, Rational32::ZERO);
        let wide = DMatrix::from_fn(5, 6, |i, j| Rational32::new((6 * i + j) as i32, 3).unwrap());
        let c = wide.view_with_steps((1, 0), (2, 3), (1, 1));
        let mut seen = Vec::new();
        let out = left.checked_gemm(&Q::ONE, &right, &Q::from_integer(3), &c, |z| {
            seen.push(z.clone());
            Ok(z)
        })?;
        assert_eq!(seen, [6, 18, 8, 20, 10, 22].map(Q::from_integer));
        assert_eq!(out.as_slice(), seen);
        let err = left.checked_gemm(&Q::ONE, &right, &Q::from_integer(3), &c, |z| {
            if z == Q::from_integer(8) {
                Err(ConversionError::Inexact)
            } else {
                Ok(z)
            }
        });
        assert_eq!(
            err,
            Err(Error::Element {
                index: 2,
                source: ConversionError::Inexact
            })
        );
        assert!(matches!(
            left.checked_gemm(&Q::ONE, &right, &Q::ONE, &wide, Ok),
            Err(Error::Shape { .. })
        ));
        let empty = DMatrix::from_element(0, 0, Rational32::ZERO);
        let out = empty.checked_gemm(&Q::ONE, &right, &Q::ONE, &right, |_| -> Result<Q, _> {
            unreachable!()
        })?;
        assert_eq!(out.shape(), (0, 3));
        Ok(())
    }
}
