//! Supplied error boxes on the strict boundary and beyond uniform contraction.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    CorrectionBox, CorrectionBoxError, CorrectionVerification, VerifiedComplexCorrection,
    VerifiedComplexCorrectionBox, VerifiedCorrection, VerifiedCorrectionBox,
};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Interval<D>;
type Rect = Complex<Axis>;

fn interval(a: i128, b: i128) -> Axis {
    Axis::new(D::new(a, 1), D::new(b, 1)).unwrap()
}
fn eye(i: usize, j: usize) -> D {
    D::from(i128::from(i == j))
}
fn real(i: usize, j: usize) -> Axis {
    match (i, j) {
        (0, 1) => interval(-15, -15),
        (1, 0) => interval(2, 2),
        _ => interval(10, 10),
    }
}
fn right(i: usize) -> Axis {
    if i == 0 {
        interval(38, 42)
    } else {
        interval(-21, -15)
    }
}
fn guess(i: usize) -> D {
    if i == 0 { D::ONE } else { D::from(-2) }
}

fn check_real<V: Index<usize, Output = Axis>>(
    uniform: CorrectionVerification<V>,
    report: CorrectionBox<V>,
) -> Test {
    let CorrectionVerification::Unresolved { evidence } = uniform else {
        panic!("uniform test must fail")
    };
    assert_eq!(report.evidence, evidence);
    assert_eq!(report.evidence.defect(), Q::new(3, 2)?);
    assert_eq!(report.test_radii, [Q::from_integer(2), Q::ONE]);
    assert_eq!(report.image_radii, [Q::new(17, 10)?, Q::new(7, 10)?]);
    let x = report.bounds.unwrap();
    assert_eq!(x[0], interval(-7, 27));
    assert_eq!(x[1], interval(-27, -13));
    // A^-1 = [[10,15],[-2,10]] / 13. Check all corner solutions
    // directly against the tightened radii and rounded endpoints.
    for s in [38, 42] {
        for t in [-21, -15] {
            for (i, n) in [10 * s + 15 * t, -2 * s + 10 * t].into_iter().enumerate() {
                let exact = Q::new(n, 130)?;
                let center = guess(i).to_rational()?;
                let (lo, hi) = x[i].as_bounds();
                assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
                let g = &report.image_radii[i];
                assert!(&center - g <= exact && exact <= &center + g);
            }
        }
    }
    Ok(())
}

fn complex(i: usize, j: usize) -> Rect {
    let width = if i == 0 { 15 } else { 2 };
    if i == j {
        Rect::new(interval(10, 10), interval(0, 0))
    } else {
        Rect::new(interval(0, 0), interval(-width, width))
    }
}
fn rhs(i: usize) -> Rect {
    let (x, y) = if i == 0 { (2, 1) } else { (3, 4) };
    Rect::new(interval(-x, x), interval(-y, y))
}
fn identity(i: usize, j: usize) -> Complex<D> {
    Complex::new(eye(i, j), D::ZERO)
}
fn widths() -> [D; 4] {
    [D::from(2), D::new(18, 1), D::new(9, 1), D::ONE]
}

fn check_complex<V: Index<usize, Output = Rect>>(
    uniform: CorrectionVerification<V>,
    report: CorrectionBox<V>,
) -> Test {
    let CorrectionVerification::Unresolved { evidence } = uniform else {
        panic!("uniform test must fail")
    };
    assert_eq!(report.evidence, evidence);
    assert_eq!(evidence.defect(), Q::new(3, 2)?);
    // Pure imaginary uncertainty swaps which axis contributes to each row.
    assert_eq!(
        report.image_radii,
        [
            Q::new(17, 10)?,
            Q::new(29, 20)?,
            Q::new(33, 50)?,
            Q::new(4, 5)?
        ]
    );
    let x = report.bounds.unwrap();
    assert_eq!(x[0], Rect::new(interval(-17, 17), interval(-15, 15)));
    let small = Axis::new(D::new(-66, 2), D::new(66, 2))?;
    assert_eq!(x[1], Rect::new(small, interval(-8, 8)));
    // A = [[1,iu],[iv,1]]. Check each of the 64 corners using
    // A^-1 = [[1,-iu],[-iv,1]] / (1+uv) over exact rationals.
    for mask in 0..64 {
        let sign = |j: usize, k: i128| if mask & (1 << j) == 0 { k } else { -k };
        let (u, v) = (sign(0, 15), sign(1, 2));
        let (a, b, c, d) = (sign(2, 2), sign(3, 1), sign(4, 3), sign(5, 4));
        let det = u128::try_from(100 + u * v)?;
        let values = [
            10 * a + u * d,
            10 * b - u * c,
            10 * c + v * b,
            10 * d - v * a,
        ];
        for (i, n) in values.into_iter().enumerate() {
            let exact = Q::new(n, det)?;
            let range = if i % 2 == 0 {
                &x[i / 2].re
            } else {
                &x[i / 2].im
            };
            let (lo, hi) = range.as_bounds();
            assert!(lo.to_rational()? <= exact && exact <= hi.to_rational()?);
            let g = &report.image_radii[i];
            assert!(-g <= exact && exact <= *g);
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn reversed_rows_and_interleaved_radii() -> Test {
    use ndarray::{Array1, Array2, s};
    let data = Array2::from_shape_fn((2, 2), |(i, j)| real(1 - i, j));
    let a = data.slice(s![..;-1,..]);
    let b = Array1::from_shape_fn(2, right);
    let y = Array1::from_shape_fn(2, guess);
    let r = Array2::from_shape_fn((2, 2), |(i, j)| eye(i, j));
    check_real(
        a.verified_correction(&b, &r, &y, 2)?,
        a.verified_correction_box(&b, &r, &y, &[D::from(2), D::ONE], 2)?,
    )?;
    let a = Array2::from_shape_fn((2, 2), |(i, j)| complex(i, j));
    let b = Array1::from_shape_fn(2, rhs);
    let y = Array1::from_elem(2, Complex::new(D::ZERO, D::ZERO));
    let r = Array2::from_shape_fn((2, 2), |(i, j)| identity(i, j));
    check_complex(
        a.verified_complex_correction(&b, &r, &y, 2)?,
        a.verified_complex_correction_box(&b, &r, &y, &widths(), 2)?,
    )
}

#[cfg(feature = "nalgebra")]
#[test]
fn stepped_matrix_and_interleaved_radii() -> Test {
    use nalgebra::{Matrix2, Matrix3, Vector2};
    let a = Matrix2::from_fn(real);
    let b = Vector2::new(right(0), right(1));
    let y = Vector2::new(guess(0), guess(1));
    let r = Matrix2::from_fn(eye);
    check_real(
        a.verified_correction(&b, &r, &y, 2)?,
        a.verified_correction_box(&b, &r, &y, &[D::from(2), D::ONE], 2)?,
    )?;
    let a = Matrix2::from_fn(complex);
    let b = Vector2::new(rhs(0), rhs(1));
    let y = Vector2::from_element(Complex::new(D::ZERO, D::ZERO));
    let data = Matrix3::from_fn(|i, j| {
        if i % 2 == 0 && j % 2 == 0 {
            identity(i / 2, j / 2)
        } else {
            Complex::new(D::NAN, D::NAN)
        }
    });
    let r = data.view_with_steps((0, 0), (2, 2), (1, 1));
    check_complex(
        a.verified_complex_correction(&b, &r, &y, 2)?,
        a.verified_complex_correction_box(&b, &r, &y, &widths(), 2)?,
    )
}

#[cfg(feature = "ndarray")]
#[test]
fn exact_inclusion_before_output_rounding() -> Test {
    use ndarray::{Array1, Array2};
    let a = Array2::from_shape_fn((2, 2), |(i, j)| real(i, j));
    let b = Array1::from_shape_fn(2, right);
    let y = Array1::from_shape_fn(2, guess);
    let r = Array2::from_shape_fn((2, 2), |(i, j)| eye(i, j));
    let touch = D::new(17, 1);
    let eps = D::new(1, 90);
    for first in [&touch - &eps, touch.clone(), &touch + &eps] {
        let expected = first > touch;
        let result = a.verified_correction_box(&b, &r, &y, &[first, D::ONE], 1)?;
        assert_eq!(result.image_radii[0], Q::new(17, 10)?);
        assert_eq!(result.bounds.is_some(), expected);
        if let Some(bounds) = result.bounds {
            // The rounded endpoint 3 exceeds the exact test box.
            // Strict inclusion applies to the rational image.
            assert_eq!(bounds[0], interval(-7, 30));
        }
    }
    let a = Array2::from_shape_fn((2, 2), |(i, j)| complex(i, j));
    let b = Array1::from_shape_fn(2, rhs);
    let y = Array1::from_elem(2, Complex::new(D::ZERO, D::ZERO));
    let r = Array2::from_shape_fn((2, 2), |(i, j)| identity(i, j));
    let mut x = widths();
    x[0] = touch;
    let result = a.verified_complex_correction_box(&b, &r, &y, &x, 10)?;
    assert!(result.bounds.is_none());
    assert_eq!(result.image_radii[0], result.test_radii[0]);
    assert_eq!(
        a.verified_complex_correction_box(&b, &r, &y, &x[..2], 4),
        Err(CorrectionBoxError::Length {
            expected: 4,
            actual: 2
        })
    );
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn empty_singular_and_invalid_test_boxes() -> Test {
    use nalgebra::{DMatrix, DVector};
    use numkit_arrays::{CorrectionError, VerificationError};
    let run = |n: usize, x: &[D], invertible: bool| {
        let a = DMatrix::from_fn(n, n, |i, j| {
            if i == j && invertible {
                interval(10, 10)
            } else {
                interval(0, 0)
            }
        });
        let r = DMatrix::from_fn(n, n, eye);
        let b = DVector::from_element(n, interval(0, 0));
        let y = DVector::from_element(n, D::ZERO);
        a.verified_correction_box(&b, &r, &y, x, 1)
    };
    let empty = run(0, &[], true)?;
    assert!(empty.bounds.unwrap().is_empty());
    assert!(empty.image_radii.is_empty());
    let small = D::new(1, 1024);
    let exact = run(1, core::slice::from_ref(&small), true)?;
    assert_eq!(exact.image_radii, [Q::ZERO]);
    assert_eq!(exact.bounds.unwrap()[0], interval(0, 0));
    let singular = run(1, &[small], false)?;
    assert_eq!(singular.image_radii, singular.test_radii);
    assert!(singular.bounds.is_none());
    assert_eq!(
        run(2, &[D::ONE], true),
        Err(CorrectionBoxError::Length {
            expected: 2,
            actual: 1
        })
    );
    for x in [D::ZERO, -D::ZERO, -D::ONE, D::NAN, D::INFINITY] {
        assert_eq!(
            run(2, &[D::ONE, x], true),
            Err(CorrectionBoxError::InvalidRadius(1))
        );
    }
    for x in [D::new(1, 1025), D::new(1, -1024)] {
        assert_eq!(
            run(1, &[x], true),
            Err(CorrectionBoxError::Correction(
                CorrectionError::Verification(VerificationError::Limit)
            ))
        );
    }
    Ok(())
}
