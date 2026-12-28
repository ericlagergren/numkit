//! Parallel dots and scaled products must agree with serial finalization.
#![cfg(all(
    feature = "rayon",
    any(feature = "ndarray", feature = "nalgebra", feature = "faer")
))]

use numkit::{ConversionError, Rational as Q};
use numkit_arrays::{CheckedMatMul, Error, ParallelMatMul};

type Test = Result<(), Box<dyn std::error::Error + Send + Sync>>;

fn pools(test: impl Fn() -> Test + Sync) -> Test {
    for n in [1, 2, 4] {
        rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()?
            .install(&test)?;
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use std::{cell::RefCell, rc::Rc};

    use ndarray::{Array2, arr2, s};
    use numkit::{Context, Decimal as D, Fixed32, Rounding, Status};
    use numkit_arrays::{CheckedGemm, ParallelGemm};

    use super::{CheckedMatMul, ConversionError, Error, ParallelMatMul, Q, Test, pools};

    #[test]
    fn strided_operands_and_ordered_mutable_finalization() -> Test {
        // 667 outputs span several windows, including a partial final one.
        let data = Array2::from_shape_fn((29, 12), |(i, j)| D::new((i * 7 + j) as i128 - 13, 2));
        let a = data.slice(s![..;-1, ..;2]);
        let rhs = Array2::from_shape_fn((23, 6), |(i, j)| D::new((i + j * 5) as i128 - 17, 1));
        let b = rhs.t();
        let c = Array2::from_shape_fn((23, 29), |(i, j)| D::from((i * 29 + j) as i32));
        let alpha = Q::new(-2, 3)?;
        let beta = Q::new(5, 7)?;
        let mut reference = Context::new(3)?;
        let serial = a.checked_matmul(&b, |dot| Ok(dot.finish_round(&mut reference)))?;
        assert!(reference.status().intersects(Status::INEXACT));
        let scaled = a.checked_gemm(&alpha, &b, &beta, &c.t(), Ok)?;
        pools(|| {
            let seen = Rc::new(RefCell::new(Vec::new()));
            let mut cx = Context::new(3)?;
            let caller = std::thread::current().id();
            let output = a.par_checked_matmul(&b, |dot| {
                assert_eq!(std::thread::current().id(), caller);
                let value = dot.finish_round(&mut cx);
                seen.borrow_mut().push(value.clone());
                Ok(value)
            })?;
            assert_eq!(serial, output);
            assert_eq!(reference.status(), cx.status());
            assert!(seen.borrow().iter().eq(serial.iter()));
            let mut order = Vec::new();
            let out = a.par_checked_gemm(&alpha, &b, &beta, &c.t(), |q| {
                order.push(q.clone());
                Ok(q)
            })?;
            assert_eq!(scaled, out);
            assert!(order.iter().eq(out.iter()));
            Ok(())
        })
    }

    #[test]
    fn single_rounding_and_empty_shapes() -> Test {
        type T = Fixed32<1>;
        let a = arr2(&[[T::from_raw(5); 2], [T::MAX, -T::MAX]]);
        let b = arr2(&[[T::from_raw(1), T::MAX]; 2]);
        let out = a.par_checked_matmul(&b, |s| s.finish_round::<1>(Rounding::HalfEven))?;
        assert_eq!(out, arr2(&[[T::from_raw(1), T::MAX], [T::ZERO, T::ZERO]]));
        let empty = Array2::from_elem((2, 0), Q::ZERO);
        let other = Array2::from_elem((0, 3), Q::ZERO);
        let mut calls = 0;
        let z = empty.par_checked_matmul(&other, |s| {
            calls += 1;
            Ok(s.into_inner())
        })?;
        assert_eq!(calls, 6);
        assert_eq!(z, Array2::from_elem((2, 3), Q::ZERO));
        let c = Array2::from_elem((2, 3), Q::ONE);
        assert_eq!(
            empty.par_checked_gemm(&Q::ONE, &other, &-Q::ONE, &c, Ok)?,
            Array2::from_elem((2, 3), -Q::ONE)
        );
        let none = empty
            .t()
            .par_checked_matmul(&empty, |_| -> Result<Q, _> { unreachable!() })?;
        assert_eq!(none.dim(), (0, 0));
        let large = Array2::from_elem((isize::MAX as usize, 0), Q::ZERO);
        assert!(matches!(
            large.par_checked_matmul(&other, |_| -> Result<Q, _> { unreachable!() }),
            Err(Error::Shape { .. })
        ));
        assert!(matches!(
            empty.par_checked_gemm(&Q::ONE, &other, &Q::ONE, &c.t(), Ok),
            Err(Error::Shape { .. })
        ));
        Ok(())
    }

    #[test]
    fn earlier_finalizer_error_beats_later_worker_errors() -> Test {
        let mut a = Array2::from_elem((5, 1), D::ONE);
        a[(4, 0)] = D::NAN;
        let mut b = Array2::from_elem((1, 400), D::ONE);
        b[(0, 269)] = D::INFINITY;
        b[(0, 270)] = D::NAN;
        let c = Array2::from_elem((5, 400), D::ZERO);
        pools(|| {
            for fail in [0, 255, 256, 268, 269, 271] {
                let mut calls = 0;
                let record = |calls: &mut usize| {
                    let i = *calls;
                    *calls += 1;
                    if i == fail {
                        Err(ConversionError::Inexact)
                    } else {
                        Ok(())
                    }
                };
                let result = a.par_checked_matmul(&b, |_| record(&mut calls));
                let expected = Error::Element {
                    index: fail.min(269),
                    source: if fail < 269 {
                        ConversionError::Inexact
                    } else {
                        ConversionError::NonFinite
                    },
                };
                assert_eq!(result, Err(expected.clone()));
                assert_eq!(calls, (fail + 1).min(269));

                calls = 0;
                let result = a.par_checked_gemm(&Q::ZERO, &b, &Q::ZERO, &c, |_| record(&mut calls));
                assert_eq!(result, Err(expected));
                assert_eq!(calls, (fail + 1).min(269));
            }
            Ok(())
        })
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3x2};
    use numkit::Bid64;
    use numkit_arrays::{CheckedGemm, ParallelGemm};

    use super::{CheckedMatMul, ConversionError, Error, ParallelMatMul, Q, Test, pools};

    #[test]
    fn stepped_view_times_static_matrix_with_strided_addend() -> Test {
        let a = DMatrix::from_fn(37, 6, |r, c| Q::from_integer((7 * r + c) as i128 - 23));
        let view = a.view_with_steps((0, 1), (19, 3), (1, 1));
        let b = Matrix3x2::new(-2, 3, 7, 5, -9, 12).map(Q::from_integer);
        let c = a.view((1, 2), (19, 2));
        let alpha = Q::new(1, 3)?;
        let beta = Q::new(2, 9)?;
        let ab = view.checked_matmul(&b, |s| Ok(s.into_inner()))?;
        let scaled = view.checked_gemm(&alpha, &b, &beta, &c, Ok)?;
        pools(|| {
            let output = view.par_checked_matmul(&b, |s| Ok(s.into_inner()))?;
            assert_eq!(output, ab);
            let mut seen = vec![];
            let out = view.par_checked_gemm(&alpha, &b, &beta, &c, |x| {
                seen.push(x.clone());
                Ok(x)
            })?;
            assert_eq!(out, scaled);
            assert_eq!(out.as_slice(), seen);
            for i in 0..19 {
                for j in 0..2 {
                    assert_eq!(out[(i, j)], &alpha * &ab[(i, j)] + &beta * &c[(i, j)]);
                }
            }
            Ok(())
        })
    }

    #[test]
    fn first_failure_is_column_major() -> Test {
        let a = DMatrix::from_element(131, 2, Bid64::ONE);
        let mut b = DMatrix::from_element(2, 4, Bid64::ONE);
        b[(1, 2)] = Bid64::INFINITY;
        let mut c = DMatrix::from_element(131, 4, Bid64::ZERO);
        c[(84, 1)] = Bid64::NAN;
        pools(|| {
            let mut calls = 0;
            let out = a.par_checked_matmul(&b, |_| {
                calls += 1;
                Ok(())
            });
            assert_eq!(calls, 262);
            assert_eq!(
                out,
                Err(Error::Element {
                    index: 262,
                    source: ConversionError::NonFinite
                })
            );
            assert_eq!(
                a.par_checked_gemm(&Q::ONE, &b, &Q::ZERO, &c, Ok),
                Err(Error::Element {
                    index: 215,
                    source: ConversionError::NonFinite
                })
            );
            assert!(matches!(
                b.par_checked_matmul(&a, |_| Ok(())),
                Err(Error::Shape { .. })
            ));
            Ok(())
        })
    }
}

#[cfg(feature = "faer")]
mod fa {
    use faer::Mat;
    use numkit::Decimal;

    use super::{CheckedMatMul, ConversionError, Error, ParallelMatMul, Q, Test, pools};

    #[test]
    fn reversed_transposed_and_shared_views() -> Test {
        let a = Mat::from_fn(5, 19, |i, j| Q::from_integer((i + 7 * j) as i128 - 2));
        let b = a.reverse_rows_and_cols();
        let x = a.transpose();
        let expect = x.checked_matmul(&b, |s| Ok(s.into_inner()))?;
        pools(|| {
            let mut seen = vec![];
            let actual = x.par_checked_matmul(&b, |s| {
                let value = s.into_inner();
                seen.push(value.clone());
                Ok(value)
            })?;
            assert_eq!(expect, actual);
            for (index, v) in seen.iter().enumerate() {
                assert_eq!(v, &actual[(index % 19, index / 19)]);
            }
            Ok(())
        })?;
        let mut empty = Mat::from_fn(3, 0, |_, _| Q::ZERO);
        let rhs = Mat::from_fn(0, 2, |_, _| Q::ZERO);
        let result = empty
            .as_mut()
            .par_checked_matmul(&rhs, |s| Ok(s.into_inner()))?;
        assert_eq!(result, Mat::from_fn(3, 2, |_, _| Q::ZERO));
        Ok(())
    }

    #[test]
    fn column_major_failures_and_shapes() {
        let a = Mat::from_fn(3, 1, |_, _| Decimal::ONE);
        let b = Mat::from_fn(
            1,
            4,
            |_, j| if j == 2 { Decimal::NAN } else { Decimal::ONE },
        );
        let out = a.par_checked_matmul(&b, |_| Ok(Decimal::ONE));
        assert_eq!(
            out,
            Err(Error::Element {
                index: 6,
                source: ConversionError::NonFinite
            })
        );
        assert!(matches!(
            a.par_checked_matmul(&b, |_| Ok(())),
            Err(Error::Shape { .. })
        ));
        assert!(matches!(
            a.par_checked_matmul(&a, |_| Ok(Decimal::ONE)),
            Err(Error::Shape { .. })
        ));
    }
}
