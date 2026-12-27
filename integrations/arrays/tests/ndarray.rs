//! Operations on owned arrays, strided slices and dynamic dimensions.
#![cfg(feature = "ndarray")]

use ndarray::{Array1, Array2, arr1, arr2, s};
use numkit::{Bid32, ConversionError, Fixed32, Rational, Rational32, Rounding, Scaled128};
use numkit_arrays::{CheckedArray, Error};

type F = Fixed32<0>;

#[test]
fn reversed_stride_and_transpose() -> Result<(), Box<dyn std::error::Error>> {
    let a = Array2::from_shape_fn((3, 4), |(i, j)| F::from_raw((i * 4 + j) as i32));
    let left = a.slice(s![..;-1, ..;2]);
    let b = arr2(&[[1, 2, 3], [4, 5, 6]]).mapv(F::from_raw);
    let right = b.t();
    assert_eq!(
        left.checked_add(&right)?,
        arr2(&[[9, 14], [6, 11], [3, 8]]).mapv(F::from_raw)
    );
    let products = left.checked_mul(&right.into_dyn())?;
    assert_eq!(
        products,
        arr2(&[[8, 40], [8, 30], [0, 12]]).mapv(F::from_raw)
    );
    let dot = left.exact_dot(&b.t())?;
    assert_eq!(dot.finish_round::<0>(Rounding::HalfEven)?, F::from_raw(98));
    Ok(())
}

#[test]
fn validate_shape_before_arithmetic() -> Result<(), Box<dyn std::error::Error>> {
    let a = Array2::from_elem((2, 3), F::MAX);
    let b = Array1::from_elem(6, F::MAX);
    let err = Error::Shape {
        left: vec![2, 3],
        right: vec![6],
    };
    assert_eq!(a.checked_add(&b).unwrap_err(), err);
    assert_eq!(a.exact_dot(&b).unwrap_err(), err);
    assert!(a.checked_mul(&a.row(0)).is_err());
    let empty = a.slice(s![..0, ..]);
    assert!(empty.exact_dot(&empty)?.is_empty());
    assert_eq!(empty.checked_add(&empty)?.shape(), &[0, 3]);
    Ok(())
}

#[test]
fn dot_preserves_cancellation_and_rounds_once() -> Result<(), Box<dyn std::error::Error>> {
    let x = arr1(&[F::MAX, F::from_raw(9), F::MAX]);
    let y = arr1(&[F::MAX, F::from_raw(1), -F::MAX]);
    assert_eq!(
        x.checked_mul(&y).unwrap_err(),
        Error::Element {
            index: 0,
            source: ConversionError::Range
        }
    );
    assert_eq!(
        x.exact_dot(&y)?.finish_round::<0>(Rounding::HalfEven)?,
        F::from_raw(9)
    );

    type T = Fixed32<1>;
    let x = arr1(&[T::from_raw(5); 2]);
    let y = arr1(&[T::from_raw(1); 2]);
    assert_eq!(x.checked_mul(&y)?, arr1(&[T::ZERO; 2]));
    let dot = x.exact_dot(&y)?;
    assert_eq!(dot.finish_round::<1>(Rounding::HalfEven)?, T::from_raw(1));
    assert_eq!(
        dot.finish_round::<2>(Rounding::HalfEven)?,
        Fixed32::<2>::from_raw(10)
    );
    Ok(())
}

#[test]
fn indexed_errors_and_other_accumulators() -> Result<(), Box<dyn std::error::Error>> {
    let values = arr2(&[[Bid32::ONE, Bid32::NAN], [Bid32::ONE, Bid32::ONE]]);
    assert_eq!(
        values.t().exact_dot(&values.t()).unwrap_err(),
        Error::Element {
            index: 2,
            source: ConversionError::NonFinite
        }
    );
    let high = Rational32::new(i32::MAX, 1)?;
    let x = arr1(&[high, Rational32::ONE, high]);
    let y = arr1(&[high, Rational32::ONE, Rational32::new(-i32::MAX, 1)?]);
    assert_eq!(x.exact_dot(&y)?.into_inner(), Rational::ONE);
    assert!(x.checked_zip(&y, |a, b| a.checked_mul(*b)).is_err());
    let a = arr1(&[Scaled128::new(15, 1), Scaled128::new(-25, 2)]);
    let dot = a.exact_dot(&a)?;
    assert_eq!(
        dot.finish_to(4, Rounding::HalfEven)?.0,
        Scaled128::new(23125, 4)
    );
    Ok(())
}
