//! Check ordered enclosures and the two contributions to their radii.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Decimal as D, Interval, Rational as Q};
use numkit_arrays::{
    EigenError as Error, EigenvalueVerification as ResultKind, VerifiedSymmetricEigenvalues,
};

type I = Interval<D>;

fn span(a: i32, b: i32) -> I {
    I::new(D::from(a), D::from(b)).unwrap()
}

fn point(a: i32) -> I {
    span(a, a)
}

fn q(x: &D) -> Q {
    x.to_rational().unwrap()
}

fn symmetric(a: I, b: I, c: I) -> Vec<I> {
    vec![a, b.clone(), b, c]
}

// Test √r in [l,h] over exact fractions, without a floating oracle.
fn root(l: Q, h: Q, r: &Q) {
    assert!(l <= Q::ZERO || &l * &l <= *r);
    assert!(h >= Q::ZERO && &h * &h >= *r);
}

// The two ordered roots are (a + c ± √((a−c)²+4b²))/2.
fn contains_pair(values: &[I], a: i128, b: i128, c: i128) {
    let r = Q::from_integer((a - c).pow(2) + 4 * b * b);
    let shift = |x: &D| q(x) * Q::from_integer(2) - Q::from_integer(a + c);
    let (l, h) = values[0].as_bounds();
    root(-shift(h), -shift(l), &r);
    let (l, h) = values[1].as_bounds();
    root(shift(l), shift(h), &r);
}

fn corners<M: VerifiedSymmetricEigenvalues>(matrix: &impl Fn(usize, Vec<I>) -> M) {
    for digits in [2, 13, 32] {
        for scale in [1, 3, 11] {
            let a = matrix(2, symmetric(span(-scale, scale), span(2, 4), span(-1, 3)));
            let out = a
                .verified_symmetric_eigenvalues(&D::ZERO, 1, digits)
                .unwrap();
            let ResultKind::Certified {
                values,
                input_radius,
                solver_radius,
                approximation,
            } = out
            else {
                panic!("well-conditioned midpoint");
            };
            assert_eq!(input_radius, D::from((scale + 1).max(3)));
            let radius = q(&input_radius) + q(&solver_radius);
            for (x, d) in values.iter().zip(&approximation.values) {
                let (l, h) = x.as_bounds();
                assert!(q(l) <= q(d) - &radius && q(d) + &radius <= q(h));
            }
            for a in [-i128::from(scale), 0, i128::from(scale)] {
                for b in 2..=4 {
                    for c in [-1, 1, 3] {
                        contains_pair(&values, a, b, c);
                    }
                }
            }
        }
    }
}

fn directed_radius<M: VerifiedSymmetricEigenvalues>(matrix: &impl Fn(usize, Vec<I>) -> M) {
    // At two digits for b = 1, c = 2 the residual is 0.012 and
    // max |VᵀV−I| is 0.0092. Rounding the square root to nearest
    // would return 0.024223894526163, failing the squared inequality.
    for digits in [1, 2, 3, 4, 5, 6, 16] {
        for b in 1..=7 {
            for c in 1..=9 {
                let a = matrix(2, symmetric(point(0), point(b), point(c)));
                let out = a
                    .verified_symmetric_eigenvalues(&D::ZERO, 1, digits)
                    .unwrap();
                let ResultKind::Certified {
                    values,
                    solver_radius,
                    input_radius,
                    approximation,
                } = out
                else {
                    panic!("unexpected unresolved pair");
                };
                assert!(input_radius.is_zero());
                assert!(solver_radius >= D::ZERO);
                let two = Q::from_integer(2);
                let eta = q(&approximation.max_orthogonality_error);
                let gap = Q::ONE - &two * eta;
                let residual = two * q(&approximation.max_residual);
                let bound = q(&solver_radius);
                assert!(gap > Q::ZERO);
                assert!(&bound * &bound * gap >= &residual * &residual);
                contains_pair(&values, 0, b.into(), c.into());
            }
        }
    }
}

fn strict_defect<M: VerifiedSymmetricEigenvalues>(matrix: &impl Fn(usize, Vec<I>) -> M) {
    // The sorted values are −1, repeated zeroes, 9. At precision 1,
    // the rotation rounds to (0.9, 0.3) and max |VᵀV−I| = 0.10.
    for n in [9, 10, 11, 16] {
        let mut v = vec![point(0); n * n];
        v[1] = point(3);
        v[n] = point(3);
        v[n + 1] = point(8);
        let a = matrix(n, v);
        for digits in [1, 18] {
            let out = a
                .verified_symmetric_eigenvalues(&D::ZERO, 1, digits)
                .unwrap();
            if digits == 1 && n >= 10 {
                let ResultKind::Unresolved { defect, .. } = out else {
                    panic!("strict defect test failed");
                };
                assert_eq!(defect, D::new(n as i128, 1));
            } else {
                let ResultKind::Certified { values, .. } = out else {
                    panic!("expected certificate");
                };
                assert_eq!(values.len(), n);
                assert!(values[0].contains(-D::ONE));
                assert!(values[1..n - 1].iter().all(I::contains_zero));
                assert!(values[n - 1].contains(D::from(9)));
            }
        }
    }
}

fn rounding_and_crossings<M: VerifiedSymmetricEigenvalues>(matrix: &impl Fn(usize, Vec<I>) -> M) {
    for (l, h, beta, gamma) in [
        ("1.00", "1.09", "0.09", "0"),
        ("1.04", "1.06", "0.02", "0.04"),
        ("-1.001e-512", "1e-512", "1.0005e-512", "0"),
        ("9.99e512", "9.99e512", "0", "1e510"),
    ] {
        let x = I::new(l.parse().unwrap(), h.parse().unwrap()).unwrap();
        let a = matrix(1, vec![x.clone()]);
        let out = a.verified_symmetric_eigenvalues(&D::ZERO, 0, 2).unwrap();
        let ResultKind::Certified {
            values,
            input_radius,
            solver_radius,
            ..
        } = out
        else {
            panic!("scalar");
        };
        assert!(values[0].encloses(x));
        assert_eq!(input_radius, beta.parse::<D>().unwrap());
        assert_eq!(solver_radius, gamma.parse::<D>().unwrap());
    }
    // The two diagonal positions can swap order within this family.
    let a = matrix(2, symmetric(span(1, 3), point(0), span(2, 4)));
    let out = a.verified_symmetric_eigenvalues(&D::ZERO, 0, 512).unwrap();
    let ResultKind::Certified { values, .. } = out else {
        panic!("diagonal");
    };
    assert_eq!(values, [span(1, 3), span(2, 4)]);
}

fn limits<M: VerifiedSymmetricEigenvalues>(matrix: &impl Fn(usize, Vec<I>) -> M) {
    let empty = matrix(0, vec![]);
    let check = |p, n| empty.verified_symmetric_eigenvalues(&D::ZERO, n, p);
    assert!(matches!(check(3, 0), Ok(ResultKind::Certified { values, .. }) if values.is_empty()));
    assert!(matches!(check(0, 0), Err(Error::Limit)));
    for (p, n) in [(513, 0), (2, 65)] {
        assert!(
            matches!(check(p, n), Ok(ResultKind::Certified { values, .. }) if values.is_empty())
        );
    }
    let x = matrix(2, symmetric(point(0), point(1), point(0)));
    assert!(matches!(
        x.verified_symmetric_eigenvalues(&D::ZERO, 0, 12),
        Err(Error::NoConvergence { sweeps: 0, .. })
    ));
    // Equal midpoints alone are insufficient to establish symmetry.
    let y = matrix(2, vec![point(1), span(-1, 1), point(0), point(1)]);
    assert!(matches!(
        y.verified_symmetric_eigenvalues(&D::ZERO, 0, 1),
        Err(Error::NotSymmetric { row: 1, column: 0 })
    ));
    for t in [-D::ONE, D::INFINITY, D::NAN] {
        assert!(matches!(
            x.verified_symmetric_eigenvalues(&t, 1, 2),
            Err(Error::InvalidTolerance)
        ));
    }
    for (a, expected_len) in [
        (matrix(17, vec![point(0); 17 * 17]), 17),
        (
            matrix(1, vec![I::singleton("1e513".parse().unwrap()).unwrap()]),
            1,
        ),
        (
            matrix(1, vec![I::singleton("1e-513".parse().unwrap()).unwrap()]),
            1,
        ),
    ] {
        assert!(matches!(
            a.verified_symmetric_eigenvalues(&D::ZERO, 1, 2),
            Ok(ResultKind::Certified { values, .. }) if values.len() == expected_len
        ));
    }
}

fn exercise<M: VerifiedSymmetricEigenvalues>(matrix: impl Fn(usize, Vec<I>) -> M) {
    corners(&matrix);
    directed_radius(&matrix);
    strict_defect(&matrix);
    rounding_and_crossings(&matrix);
    limits(&matrix);
}

#[cfg(feature = "ndarray")]
#[test]
fn ndarray_and_strided_views() {
    use ndarray::{Array2, s};

    exercise(|n, v| Array2::from_shape_vec((n, n), v).unwrap());
    let mut a = Array2::from_elem((4, 4), span(-3, -2));
    a.slice_mut(s![..;2,..;2])
        .assign(&Array2::from_shape_vec((2, 2), symmetric(point(0), point(1), point(2))).unwrap());
    let v = a.slice(s![..;2,..;2]);
    let out = v.verified_symmetric_eigenvalues(&D::ZERO, 1, 12).unwrap();
    assert!(matches!(out, ResultKind::Certified { values, .. } if values.len() == 2));
    assert!(matches!(
        a.slice(s![..;2,..])
            .verified_symmetric_eigenvalues(&D::ZERO, 1, 12),
        Err(Error::Shape(_))
    ));
}

#[cfg(feature = "nalgebra")]
#[test]
fn nalgebra_and_static_views() {
    use nalgebra::{DMatrix, Matrix2};

    exercise(|n, v| DMatrix::from_row_slice(n, n, &v));
    let a = Matrix2::new(point(0), point(1), point(1), point(2));
    let v = a.fixed_view::<2, 2>(0, 0);
    let out = v.verified_symmetric_eigenvalues(&D::ZERO, 1, 12).unwrap();
    assert!(matches!(out, ResultKind::Certified { values, .. } if values.len() == 2));
    assert!(matches!(
        a.row(0).verified_symmetric_eigenvalues(&D::ZERO, 1, 12),
        Err(Error::Shape(_))
    ));
}
