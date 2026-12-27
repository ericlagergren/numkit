//! Borrow faer storage without requiring native floating-point arithmetic.
#![cfg(feature = "faer")]

use faer::{Mat, MatRef};
use numkit::{Bid64, Context, ConversionError, Decimal, Fixed32, Rational, Rounding, Status};
use numkit_arrays::{CheckedArray, CheckedMatMul, Error};

type T = Fixed32<1>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn non_copy_rationals_and_overlapping_views() -> Test {
    let large = Rational::from_integer(i128::MAX);
    let mut a = Mat::from_fn(2, 3, |i, j| {
        &large * Rational::new(1 + (3 * i + j) as i128, 7).unwrap()
    });
    let b = a.reverse_rows_and_cols();
    let mut reference = Rational::ZERO;
    for i in 0..2 {
        for j in 0..3 {
            reference += &a[(i, j)] * &a[(1 - i, 2 - j)];
        }
    }
    assert_eq!(a.exact_dot(&b)?.into_inner(), reference);
    let gram = a
        .transpose()
        .checked_matmul(&a, |dot| Ok(dot.into_inner()))?;
    assert_eq!(gram.shape(), (3, 3));
    for i in 0..3 {
        for j in 0..3 {
            assert_eq!(
                gram[(i, j)],
                &a[(0, i)] * &a[(0, j)] + &a[(1, i)] * &a[(1, j)]
            );
        }
    }
    let right = Mat::from_fn(2, 3, |_, _| Rational::ONE);
    let sum = a.as_mut().checked_zip(&right, |x, y| Ok(x + y))?;
    assert_eq!(sum[(1, 2)], &a[(1, 2)] + Rational::ONE);
    Ok(())
}

#[test]
fn decimal_context_after_cancellation() -> Test {
    let data = [Decimal::new(1, -500), Decimal::ONE, Decimal::new(-1, -500)];
    let a = MatRef::from_row_major_slice(&data, 1, 3);
    let b = Mat::full(3, 1, Decimal::ONE);
    let mut context = Context::new(6)?;
    let y = a.checked_matmul(&b, |dot| Ok(dot.finish_round(&mut context)))?;
    assert_eq!(y[(0, 0)], Decimal::ONE);
    Ok(())
}

#[test]
fn padded_reversed_and_row_major_inputs() -> Test {
    let storage = [1, 2, 900, 3, 4, 900, 5, 6, 900].map(T::from_raw);
    let a = MatRef::from_column_major_slice_with_stride(&storage, 2, 3, 3).reverse_rows();
    let values = [4, 8, 10, 7, 1, 3].map(T::from_raw);
    let b = MatRef::from_row_major_slice(&values, 2, 3).reverse_cols();
    // a = [[2,4,6],[1,3,5]], b = [[10,8,4],[3,1,7]] in raw units.
    let sums = a.checked_add(&b)?;
    assert_eq!(sums.shape(), (2, 3));
    assert_eq!(sums[(0, 2)].raw(), 10);
    assert_eq!(sums[(1, 0)].raw(), 4);
    let dot = a.exact_dot(&b)?;
    assert_eq!(dot.finish_round::<2>(Rounding::HalfEven)?.raw(), 117);
    for mode in [Rounding::Floor, Rounding::HalfEven, Rounding::Ceiling] {
        let out = a.checked_matmul(&b.transpose(), |dot| dot.finish_round::<1>(mode))?;
        assert_eq!(out.shape(), (2, 2));
        for i in 0..2 {
            for j in 0..2 {
                let expected: Rational = (0..3)
                    .map(|k| {
                        Rational::new(
                            i128::from(a[(i, k)].raw()) * i128::from(b[(j, k)].raw()),
                            100,
                        )
                        .unwrap()
                    })
                    .sum();
                assert_eq!(
                    Decimal::new(i128::from(out[(i, j)].raw()), 1),
                    expected.to_decimal_scale(1, mode)?.0
                );
            }
        }
    }
    Ok(())
}

#[test]
fn one_rounding_and_extreme_cancellation() -> Test {
    let a = Mat::full(1, 2, T::from_raw(5));
    let b = Mat::full(2, 1, T::from_raw(1));
    let product = a.checked_matmul(&b, |dot| dot.finish_round::<1>(Rounding::HalfEven))?;
    assert_eq!(product[(0, 0)], T::from_raw(1));
    let left = [Bid64::MAX, Bid64::ONE, Bid64::MAX];
    let right = [Bid64::MAX, Bid64::ONE, -Bid64::MAX];
    let a = MatRef::from_row_major_slice(&left, 1, 3);
    let b = MatRef::from_column_major_slice(&right, 3, 1);
    let product = a.checked_matmul(&b, |dot| Ok(dot.finish_round(Rounding::HalfEven)))?;
    let (x, flags) = product[(0, 0)];
    assert_eq!(x, Bid64::ONE);
    assert!(!flags.intersects(Status::OVERFLOW | Status::INEXACT));
    Ok(())
}

#[test]
fn logical_error_order_and_early_stop() {
    let a = Mat::full(3, 2, Bid64::ONE);
    let mut b = Mat::full(3, 2, Bid64::ONE);
    b[(1, 0)] = Bid64::INFINITY;
    let reversed = b.reverse_cols();
    assert!(matches!(
        a.exact_dot(&reversed),
        Err(Error::Element {
            index: 4,
            source: ConversionError::NonFinite
        })
    ));
    assert!(matches!(
        a.exact_dot(&b.transpose()),
        Err(Error::Shape { .. })
    ));
    let mut calls = 0;
    let result = a.transpose().checked_matmul(&reversed, |dot| {
        calls += 1;
        Ok(dot.finish_round(Rounding::HalfEven).0)
    });
    assert!(matches!(
        result,
        Err(Error::Element {
            index: 2,
            source: ConversionError::NonFinite
        })
    ));
    assert_eq!(calls, 2);
    let mut order = Vec::new();
    let a = Mat::from_fn(2, 3, |i, j| T::from_raw((10 * i + j) as i32));
    let result = a.checked_zip(&a, |x, _| {
        order.push(x.raw());
        if x.raw() == 11 {
            Err(ConversionError::Range)
        } else {
            Ok(*x)
        }
    });
    assert!(matches!(
        result,
        Err(Error::Element {
            index: 3,
            source: ConversionError::Range
        })
    ));
    assert_eq!(order, [0, 10, 1, 11]);
}

#[test]
fn empty_outputs_and_inner_dimensions() -> Test {
    let a = MatRef::from_column_major_slice(&[] as &[Rational], 2, 0);
    let b = MatRef::from_column_major_slice(&[] as &[Rational], 0, 3);
    assert_eq!(a.exact_dot(&a)?.into_inner(), Rational::ZERO);
    let mut calls = 0;
    let out = a.checked_matmul(&b, |dot| {
        calls += 1;
        Ok(dot.into_inner())
    })?;
    assert_eq!(out.shape(), (2, 3));
    assert_eq!(calls, 6);
    assert_eq!(out[(1, 2)], Rational::ZERO);
    let empty = b.checked_matmul(&b.transpose(), |_| -> Result<T, _> { unreachable!() })?;
    assert_eq!(empty.shape(), (0, 0));
    Ok(())
}

#[test]
fn shape_and_capacity_precede_user_code() {
    let a = MatRef::from_column_major_slice(&[] as &[T], isize::MAX as usize, 0);
    let b = MatRef::from_column_major_slice(&[] as &[T], 0, 3);
    let never = |_| -> Result<T, _> { unreachable!() };
    assert!(matches!(
        a.checked_matmul(&b, never),
        Err(Error::Shape { .. })
    ));
    assert!(matches!(
        b.checked_matmul(&b, never),
        Err(Error::Shape { .. })
    ));
    let m = Mat::full(1, 1, T::ZERO);
    assert!(matches!(
        m.checked_matmul(&m, |_| -> Result<(), _> { unreachable!() }),
        Err(Error::Shape { .. })
    ));
}
