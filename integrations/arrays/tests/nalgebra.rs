//! Static and dynamic matrices, vectors and stepped views.
#![cfg(feature = "nalgebra")]

use nalgebra::{DMatrix, DVector, Matrix2, Vector2, Vector3};
use numkit::{Bid64, Context, ConversionError, Decimal, Fixed64, Rational, Rounding};
use numkit_arrays::{CheckedArray, Error};

type F = Fixed64<0>;

#[test]
fn strided_and_static_matrix_operands() -> Result<(), Box<dyn std::error::Error>> {
    let a = DMatrix::from_fn(4, 5, |r, c| F::from_raw((5 * r + c) as i64));
    let left = a.view_with_steps((0, 1), (2, 2), (1, 1));
    let b = Matrix2::new(1, 2, 3, 4).map(F::from_raw);
    assert_eq!(
        left.checked_sub(&b)?,
        Matrix2::new(0, 1, 8, 9).map(F::from_raw)
    );
    assert_eq!(
        left.exact_dot(&b)?.finish_round::<0>(Rounding::HalfEven)?,
        F::from_raw(92)
    );
    assert_eq!(
        b.checked_mul(&left)?,
        Matrix2::new(1, 6, 33, 52).map(F::from_raw)
    );
    Ok(())
}

#[test]
fn shapes_and_column_major_indexing() -> Result<(), Box<dyn std::error::Error>> {
    let x = DMatrix::from_element(2, 2, F::from_raw(1));
    let y = DVector::from_element(4, F::ZERO);
    let err = Error::Shape {
        left: vec![2, 2],
        right: vec![4, 1],
    };
    assert_eq!(x.checked_div(&y).unwrap_err(), err);
    assert_eq!(x.exact_dot(&y).unwrap_err(), err);
    let div = Matrix2::new(1, 0, 2, 1).map(F::from_raw);
    assert_eq!(
        x.checked_div(&div).unwrap_err(),
        Error::Element {
            index: 2,
            source: ConversionError::DivisionByZero
        }
    );
    let empty = DMatrix::<F>::from_vec(2, 0, vec![]);
    assert_eq!(empty.checked_add(&empty)?.shape(), (2, 0));
    assert!(empty.exact_dot(&empty)?.is_empty());
    Ok(())
}

#[test]
fn products_above_range_cancel_before_rounding() -> Result<(), Box<dyn std::error::Error>> {
    let a = Vector3::new(Bid64::MAX, Bid64::ONE, -Bid64::MAX);
    let b = DVector::from_vec(vec![Bid64::MAX, Bid64::ONE, Bid64::MAX]);
    let (one, flags) = a.exact_dot(&b)?.finish_round(Rounding::HalfEven);
    assert_eq!(one, Bid64::ONE);
    assert!(!flags.contains(numkit::Status::INEXACT));
    let bad = Vector2::new(Bid64::ONE, Bid64::INFINITY);
    assert_eq!(
        bad.exact_dot(&bad).unwrap_err(),
        Error::Element {
            index: 1,
            source: ConversionError::NonFinite
        }
    );
    Ok(())
}

#[test]
fn arbitrary_precision_inputs_are_borrowed() -> Result<(), Box<dyn std::error::Error>> {
    let a = Vector3::new(Decimal::new(1, -500), Decimal::ONE, Decimal::new(-1, -500));
    let b = DVector::from_element(3, Decimal::ONE);
    let mut context = Context::new(10)?;
    assert_eq!(a.exact_dot(&b)?.finish_round(&mut context), Decimal::ONE);
    let huge: Rational = "9".repeat(100).parse()?;
    let x = Vector3::new(huge.clone(), Rational::ONE, -huge);
    let y = DVector::from_element(3, Rational::ONE);
    assert_eq!(x.exact_dot(&y)?.into_inner(), Rational::ONE);
    Ok(())
}
