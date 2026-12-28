//! Exact maxima of residuals and iteration entries on complex boxes.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Complex, Decimal as D, Interval, Rational as Q};
use numkit_arrays::{CorrectionVerification, VerifiedComplexCorrection};

type Test = Result<(), Box<dyn std::error::Error>>;
type Axis = Interval<D>;
type Rect = Complex<Axis>;
type Point = Complex<D>;
type Z = Complex<Q>;

fn span(a: i128, b: i128) -> Axis {
    Axis::new(D::new(a, 1), D::new(b, 1)).unwrap()
}
fn rect(x: i128, y: i128) -> Rect {
    Rect::new(span(x, x), span(y, y))
}
fn point(x: i128, y: i128) -> Point {
    Point::new(D::new(x, 1), D::new(y, 1))
}
fn matrix(i: usize, j: usize) -> Rect {
    match (i, j) {
        (0, 0) => Rect::new(span(9, 11), span(-12, -8)),
        (0, 1) => Rect::new(span(-1, 1), span(10, 10)),
        (1, 0) => Rect::new(span(0, 0), span(-1, 1)),
        (1, 1) => Rect::new(span(9, 11), span(10, 10)),
        _ => unreachable!(),
    }
}
fn rhs(i: usize) -> Rect {
    if i == 0 {
        Rect::new(span(-1, 1), span(-10, -10))
    } else {
        Rect::new(span(-30, -30), span(9, 11))
    }
}
fn inverse(i: usize, j: usize) -> Point {
    let (a, b) = [[(5, 5), (0, -5)], [(0, 0), (5, -5)]][i][j];
    point(a, b)
}
fn approximation(i: usize) -> Point {
    if i == 0 {
        point(10, 10)
    } else {
        point(-10, 20)
    }
}

fn absolute(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}
fn exact(x: Point) -> Z {
    Z::new(x.re.to_rational().unwrap(), x.im.to_rational().unwrap())
}

fn check<V: Index<usize, Output = Rect>>(result: CorrectionVerification<V>) -> Test {
    let CorrectionVerification::Certified {
        bounds,
        evidence,
        radius,
    } = result
    else {
        panic!("expected contraction")
    };
    assert_eq!(evidence.defect(), Q::new(1, 2)?);
    let mut comparison = vec![vec![Q::ZERO; 4]; 4];
    let mut residual = vec![Q::ZERO; 4];
    let y = [exact(approximation(0)), exact(approximation(1))];
    // Seven independent coordinates. Each projected error entry is
    // affine, so some corner realizes its maximum absolute value.
    for mask in 0..128 {
        let mut bit = 0;
        let mut axis = |x: Axis| {
            let (lo, hi) = x.into_bounds();
            let high = lo != hi && {
                bit += 1;
                mask & (1 << (bit - 1)) != 0
            };
            if high { hi } else { lo }
        };
        let mut corner = |x: Rect| exact(Point::new(axis(x.re), axis(x.im)));
        let a = [
            [corner(matrix(0, 0)), corner(matrix(0, 1))],
            [corner(matrix(1, 0)), corner(matrix(1, 1))],
        ];
        let b = [corner(rhs(0)), corner(rhs(1))];
        assert_eq!(bit, 7);
        let det = a[0][0].clone() * a[1][1].clone() - a[0][1].clone() * a[1][0].clone();
        let x = [
            (a[1][1].clone() * b[0].clone() - a[0][1].clone() * b[1].clone()).checked_div(&det)?,
            (a[0][0].clone() * b[1].clone() - a[1][0].clone() * b[0].clone()).checked_div(&det)?,
        ];
        let mismatch = |k: usize| {
            b[k].clone() - a[k][0].clone() * y[0].clone() - a[k][1].clone() * y[1].clone()
        };
        for i in 0..2 {
            for (z, center, range) in [
                (&x[i].re, &y[i].re, &bounds[i].re),
                (&x[i].im, &y[i].im, &bounds[i].im),
            ] {
                let (lo, hi) = range.as_bounds();
                assert!(lo.to_rational()? <= *z && *z <= hi.to_rational()?);
                assert!(absolute(z - center) <= radius);
            }
            let r = exact(inverse(i, 0));
            let w = exact(inverse(i, 1));
            let error = r.clone() * mismatch(0) + w.clone() * mismatch(1);
            for (h, entry) in [error.re, error.im].into_iter().enumerate() {
                let old = &mut residual[2 * i + h];
                *old = old.clone().max(absolute(entry));
            }
            for j in 0..2 {
                let unit = Z::new(Q::from_integer(i128::from(i == j)), Q::ZERO);
                let d = unit - r.clone() * a[0][j].clone() - w.clone() * a[1][j].clone();
                let (u, v) = (absolute(d.re), absolute(d.im));
                for (h, k, value) in [(0, 0, &u), (0, 1, &v), (1, 0, &v), (1, 1, &u)] {
                    let old = &mut comparison[2 * i + h][2 * j + k];
                    *old = old.clone().max(value.clone());
                }
            }
        }
    }
    assert_eq!(comparison, evidence.comparison);
    assert_eq!(residual, evidence.residual);
    assert_eq!(radius, evidence.residual_norm() * Q::from_integer(2));
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn ndarray_corners() -> Test {
    use ndarray::{Array1, Array2, s};
    let a = Array2::from_shape_fn((2, 2), |(i, j)| matrix(i, j));
    let b = Array1::from_shape_fn(2, rhs);
    let data = Array2::from_shape_fn((2, 2), |(i, j)| inverse(1 - j, i));
    let r = data.slice(s![..,..;-1]).reversed_axes();
    let y = Array1::from_shape_fn(2, approximation);
    check(a.verified_complex_correction(&b, &r, &y, 3)?)
}

#[cfg(feature = "nalgebra")]
#[test]
fn nalgebra_corners() -> Test {
    use nalgebra::{Matrix2, Matrix3, Vector2};
    let a = Matrix2::from_fn(matrix);
    let b = Vector2::new(rhs(0), rhs(1));
    let data = Matrix3::from_fn(|i, j| {
        if i % 2 == 0 && j % 2 == 0 {
            inverse(i / 2, j / 2)
        } else {
            Point::new(D::NAN, D::NAN)
        }
    });
    let r = data.view_with_steps((0, 0), (2, 2), (1, 1));
    let y = Vector2::new(approximation(0), approximation(1));
    check(a.verified_complex_correction(&b, &r, &y, 18)?)
}

#[cfg(feature = "ndarray")]
#[test]
fn direct_residual_preserves_shared_uncertainty() -> Test {
    use ndarray::{arr1, arr2};
    use numkit_arrays::VerifiedCorrection;
    let a = arr2(&[[matrix(0, 0)]]);
    let b = arr1(&[rect(20, 0)]);
    let r = arr2(&[[point(5, 5)]]);
    let y = arr1(&[point(10, 10)]);
    let CorrectionVerification::Certified {
        radius, evidence, ..
    } = a.verified_complex_correction(&b, &r, &y, 1)?
    else {
        panic!("q=0.3")
    };
    // R y = i exactly. Each uncertain axis contributes to one
    // output coordinate. Treating its two copies independently
    // in the real block system gives a larger residual.
    assert_eq!(evidence.defect(), Q::new(3, 10)?);
    assert_eq!(evidence.residual, [Q::new(1, 5)?, Q::new(1, 10)?]);
    assert_eq!(radius, Q::new(2, 7)?);
    let block = arr2(&[[span(9, 11), span(8, 12)], [span(-12, -8), span(9, 11)]]);
    let r = arr2(&[[D::new(5, 1), D::new(-5, 1)], [D::new(5, 1), D::new(5, 1)]]);
    let CorrectionVerification::Certified {
        radius: loose,
        evidence: expanded,
        ..
    } = block.verified_correction(
        &arr1(&[span(20, 20), span(0, 0)]),
        &r,
        &arr1(&[D::ONE, D::ONE]),
        1,
    )?
    else {
        panic!("q=0.3")
    };
    assert_eq!(expanded.comparison, evidence.comparison);
    assert_eq!(loose, Q::new(3, 7)?);
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn exact_inverse_and_signed_residual() -> Test {
    use nalgebra::{Matrix2, Vector2};
    let a = Matrix2::new(rect(10, 10), rect(0, 20), rect(0, 0), rect(10, -10));
    let r = Matrix2::new(point(5, -5), point(0, -10), point(0, 0), point(5, 5));
    let b = Vector2::new(rect(20, 0), rect(-10, -10));
    let y = Vector2::from_element(point(0, 0));
    let CorrectionVerification::Certified {
        bounds,
        evidence,
        radius,
    } = a.verified_complex_correction(&b, &r, &y, 1)?
    else {
        panic!("R is exact")
    };
    // The first two products in R b cancel before taking any modulus.
    assert_eq!(evidence.defect(), Q::ZERO);
    assert_eq!(evidence.residual, [Q::ZERO, Q::ZERO, Q::ZERO, Q::ONE]);
    assert_eq!(radius, Q::ONE);
    assert_eq!(bounds[0], rect(0, 0));
    assert_eq!(bounds[1], Rect::new(span(0, 0), span(-10, 10)));
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn interleaved_norm_and_strict_defect() -> Test {
    use nalgebra::{Matrix1, Vector1};
    let a = Matrix1::new(rect(10, 0));
    let b = Vector1::new(rect(10, 10));
    let r = Matrix1::new(point(10, 0));
    let y = Vector1::new(point(0, 0));
    // x = 1+i. Its modulus exceeds the certified axis bound.
    let CorrectionVerification::Certified {
        radius, evidence, ..
    } = a.verified_complex_correction(&b, &r, &y, 8)?
    else {
        panic!("identity")
    };
    assert_eq!(radius, Q::ONE);
    assert_eq!(evidence.residual, [Q::ONE, Q::ONE]);
    let exact = Vector1::new(point(10, 10));
    let eps = D::new(1, 90);
    for im in [D::ONE - &eps, D::ONE, D::ONE + &eps] {
        let q = im.to_rational()?;
        let candidate = Matrix1::new(Point::new(D::ONE, im));
        match a.verified_complex_correction(&b, &candidate, &exact, 1)? {
            CorrectionVerification::Certified {
                evidence, radius, ..
            } => {
                assert!(q < Q::ONE);
                assert_eq!(radius, Q::ZERO);
                assert_eq!(evidence.defect(), q);
            }
            CorrectionVerification::Unresolved { evidence } => {
                assert!(q >= Q::ONE);
                assert_eq!(evidence.defect(), q);
                assert_eq!(evidence.residual_norm(), Q::ZERO);
            }
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn limits_and_empty_system() -> Test {
    use ndarray::{Array1, Array2};
    use numkit::ConversionError;
    use numkit_arrays::{CorrectionError as E, VerificationError as V};
    let run = |n: usize, rows: usize, x: Point| {
        let a = Array2::from_shape_fn((n, n), |(i, j)| rect(if i == j { 10 } else { 0 }, 0));
        let b = Array1::from_elem(n, rect(0, 0));
        let r = Array2::from_shape_fn(
            (rows, n),
            |(i, j)| if i == j { x.clone() } else { point(0, 0) },
        );
        let y = Array1::from_elem(n, point(0, 0));
        a.verified_complex_correction(&b, &r, &y, 4)
    };
    for n in [0, 16] {
        let CorrectionVerification::Certified {
            bounds,
            evidence,
            radius,
        } = run(n, n, point(10, 0))?
        else {
            panic!("identity")
        };
        assert_eq!(bounds.len(), n);
        assert_eq!(evidence.comparison.len(), 2 * n);
        assert_eq!(evidence.residual.len(), 2 * n);
        assert_eq!(radius, Q::ZERO);
    }
    assert_eq!(run(17, 17, point(10, 0)), Err(E::Verification(V::Limit)));
    assert_eq!(
        run(2, 3, point(10, 0)),
        Err(E::Preconditioner {
            order: 2,
            actual: (3, 2)
        })
    );
    assert_eq!(
        run(1, 1, Point::new(D::ONE, D::NAN)),
        Err(E::Verification(V::Arithmetic(ConversionError::NonFinite)))
    );
    assert_eq!(
        run(1, 1, Point::new(D::ONE, D::new(1, 1025))),
        Err(E::Verification(V::Limit))
    );
    Ok(())
}
