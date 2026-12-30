//! Independent rational residuals for both array adapters.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalQr, Qr, QrError as Error};

fn d(n: i128) -> D {
    D::new(n, 0)
}

fn small(r: Q) {
    let tol = Q::new(1, 10_u128.pow(20)).unwrap();
    assert!(r < tol && r > -&tol, "{r}");
}

fn verify(
    (m, n): (usize, usize),
    a: &impl Index<(usize, usize), Output = D>,
    factors: &Qr<impl Index<(usize, usize), Output = D>>,
) {
    let q = |i, j| factors.q()[(i, j)].to_rational().unwrap();
    let r = |i, j| factors.r()[(i, j)].to_rational().unwrap();
    let k = m.min(n);
    for i in 0..m {
        for j in 0..n {
            let mut product = Q::ZERO;
            for t in 0..k {
                product += q(i, t) * r(t, j);
            }
            small(product - a[(i, j)].to_rational().unwrap());
        }
    }
    for i in 0..k {
        for j in 0..k {
            let mut product = Q::ZERO;
            for t in 0..m {
                product += q(t, i) * q(t, j);
            }
            small(product - if i == j { Q::ONE } else { Q::ZERO });
            if i > j {
                assert_eq!(r(i, j), Q::ZERO);
            }
        }
    }
}

fn line(x: &impl Index<usize, Output = D>) {
    // Fit (0,1), (1,2), (2,2). Exact centered sums Sxy = 1, Sxx = 2.
    let intercept = x[0].to_rational().unwrap();
    let slope = x[1].to_rational().unwrap();
    small(intercept - Q::new(7, 6).unwrap());
    small(slope - Q::new(1, 2).unwrap());
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};
    use numkit::{Rounding, Status};
    use numkit_arrays::ExactSolve;

    use super::{Context, D, DecimalQr, Error, Q, d, line, small, verify};

    #[test]
    fn borrowed_views_and_reused_factors() {
        let mut a = Array2::from_elem((6, 4), D::NAN);
        a.slice_mut(s![..;2,..;2])
            .assign(&arr2(&[[1, 0], [1, 1], [1, 2]]).mapv(d));
        let view = a.slice(s![..;2,..;2]);
        let mut cx = Context::new(26).unwrap().with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let f = view.decimal_qr(&mut cx).unwrap();
        assert_eq!(f.q().dim(), (3, 2));
        assert_eq!(f.r().dim(), (2, 2));
        verify(view.dim(), &view, &f);
        let b = arr1(&[2, 0, 2, 0, 1]).mapv(d);
        line(
            &f.least_squares(&b.slice(s![..;-2]), &D::ZERO, &mut cx)
                .unwrap(),
        );
        let unit = f.least_squares(&view.column(0), &D::ZERO, &mut cx).unwrap();
        small(unit[0].to_rational().unwrap() - Q::ONE);
        small(unit[1].to_rational().unwrap());
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW | Status::INEXACT));
    }

    #[test]
    fn rectangular_factors_and_solutions_against_rational_normal_equations() {
        let mut state = 97_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            i128::from((state >> 32) % 15) - 7
        };
        let mut cx = Context::new(26).unwrap();
        for m in 1..=7 {
            for n in 1..=6 {
                let a = Array2::from_shape_fn((m, n), |(i, j)| if i == j { 50 } else { next() });
                let b = Array1::from_shape_fn(m, |_| next());
                let f = a.mapv(d).decimal_qr(&mut cx).unwrap();
                assert_eq!(f.q().dim(), (m, m.min(n)));
                assert_eq!(f.r().dim(), (m.min(n), n));
                verify((m, n), &a.mapv(d), &f);
                let result = f.least_squares(&b.mapv(d), &D::ZERO, &mut cx);
                if m < n {
                    assert_eq!(result, Err(Error::Wide));
                    continue;
                }
                let gram = Array2::from_shape_fn((n, n), |(i, j)| {
                    Q::from_integer((0..m).map(|t| a[(t, i)] * a[(t, j)]).sum())
                });
                let rhs = Array1::from_shape_fn(n, |i| {
                    Q::from_integer((0..m).map(|t| a[(t, i)] * b[t]).sum())
                });
                let exact = gram.exact_solve(&rhs).unwrap();
                for (u, v) in result.unwrap().iter().zip(&exact) {
                    small(u.to_rational().unwrap() - v);
                }
            }
        }
    }

    #[test]
    fn deficient_columns_and_absolute_cutoffs() {
        let mut cx = Context::new(28).unwrap();
        let b = arr1(&[1, 2, 3]).mapv(d);
        for (a, column) in [
            ([[0, 1], [0, 2], [0, 3]], 0),
            ([[1, 2], [2, 4], [3, 6]], 1),
            ([[1, 0], [0, 0], [0, 0]], 1),
        ] {
            let a = arr2(&a).mapv(d);
            let f = a.decimal_qr(&mut cx).unwrap();
            verify(a.dim(), &a, &f);
            assert_eq!(
                f.least_squares(&b, &D::new(1, 25), &mut cx),
                Err(Error::SmallDiagonal { column })
            );
        }
        let tiny = D::new(1, 18);
        let a = arr2(&[[d(1), d(1)], [d(0), tiny.clone()], [d(0), d(0)]]);
        let f = a.decimal_qr(&mut cx).unwrap();
        assert_eq!(
            f.least_squares(&b, &tiny, &mut cx),
            Err(Error::SmallDiagonal { column: 1 })
        );
        assert_eq!(
            f.least_squares(&a.column(1), &D::new(1, 19), &mut cx)
                .unwrap(),
            arr1(&[d(0), d(1)])
        );
    }

    #[test]
    fn empty_and_invalid_operands() {
        let mut cx = Context::DEFAULT;
        for (m, n) in [(0, 0), (3, 0), (0, 3)] {
            let f = Array2::from_elem((m, n), D::ZERO)
                .decimal_qr(&mut cx)
                .unwrap();
            assert_eq!(f.q().dim(), (m, 0));
            assert_eq!(f.r().dim(), (0, n));
            let result = f.least_squares(&Array1::from_elem(m, D::ONE), &D::ZERO, &mut cx);
            if n == 0 {
                assert!(result.unwrap().is_empty());
            } else {
                assert_eq!(result, Err(Error::Wide));
            }
        }
        let b = arr1(&[d(1)]);
        let f = arr2(&[[d(1)]]).decimal_qr(&mut cx).unwrap();
        for cutoff in [D::NAN, D::INFINITY, d(-1)] {
            assert_eq!(
                f.least_squares(&b, &cutoff, &mut cx),
                Err(Error::InvalidCutoff)
            );
        }
        for bad in [D::NAN, D::INFINITY] {
            assert_eq!(
                arr2(&[[bad.clone()]]).decimal_qr(&mut cx).unwrap_err(),
                Error::NonFinite
            );
            assert_eq!(
                f.least_squares(&arr1(&[bad]), &D::ZERO, &mut cx),
                Err(Error::NonFinite)
            );
        }
        assert_eq!(
            f.least_squares(&arr1(&[d(0), D::NAN]), &D::ZERO, &mut cx),
            Err(Error::Length {
                expected: 1,
                actual: 2
            })
        );
        assert!(cx.status().is_empty());
    }

    #[test]
    fn guard_exponents_and_final_rounding() {
        let mut cx = Context::new(24).unwrap().with_exponents(-400, 400).unwrap();
        for scale in [-400, 400] {
            let a = arr2(&[[D::new(-3, scale)], [D::new(4, scale)]]);
            let f = a.decimal_qr(&mut cx).unwrap();
            assert_eq!(f.r()[(0, 0)], D::new(5, scale));
            assert_eq!(f.q(), &arr2(&[[D::new(-6, 1)], [D::new(8, 1)]]));
        }
        let mut up = Context::new(3).unwrap().with_rounding(Rounding::Ceiling);
        let f = arr2(&[[D::new(1234, 3)]]).decimal_qr(&mut up).unwrap();
        assert_eq!(f.r()[(0, 0)], D::new(124, 2));
        for (scale, flag) in [(-10, Status::OVERFLOW), (10, Status::UNDERFLOW)] {
            let mut narrow = Context::new(2)
                .unwrap()
                .with_exponents(-1, 1)
                .unwrap()
                .with_rounding(Rounding::Down);
            let x = D::new(1, scale);
            let err = arr2(&[[x.clone()]]).decimal_qr(&mut narrow).unwrap_err();
            assert!(matches!(err, Error::Arithmetic(status) if status.contains(flag)));
            assert!(
                matches!(f.least_squares(&arr1(&[x]),&D::ZERO,&mut narrow), Err(Error::Arithmetic(status)) if status.contains(flag))
            );
        }
    }

    #[test]
    fn thin_column_with_tiny_tail() {
        // sqrt(1 + 1e-80) rounds to one, so subtracting the positive
        // norm from the leading entry would erase the reflector head.
        let mut cx = Context::new(24).unwrap();
        let tiny = D::new(1, 40);
        for lead in [d(-1), d(1)] {
            let a = arr2(&[[lead.clone()], [tiny.clone()]]);
            let f = a.decimal_qr(&mut cx).unwrap();
            assert_eq!(f.r()[(0, 0)], -&lead);
            assert_eq!(f.q()[(0, 0)], d(-1));
            assert_eq!(
                f.q()[(1, 0)],
                tiny.clone().with_sign(!lead.is_sign_negative())
            );
        }
    }

    #[test]
    fn substitution_growth_past_old_exponent_limit() {
        // Each substitution moves another 2,048 powers of ten.
        // The first entry of the solution is 1e9216.
        let a = Array2::from_shape_fn((5, 5), |(i, j)| {
            if i == j {
                D::new(1, 1024)
            } else if i + 1 == j {
                D::new(1, -1024)
            } else {
                D::ZERO
            }
        });
        let mut cx = Context::DEFAULT;
        let f = a.decimal_qr(&mut cx).unwrap();
        let b = arr1(&[0, 0, 0, 0, 1]).mapv(d);
        let x = f.least_squares(&b, &D::ZERO, &mut cx).unwrap();
        assert_eq!(x[0].abs(), D::new(1, -9216));
    }

    #[test]
    fn past_old_size_and_precision_limits() {
        let mut cx = Context::DEFAULT;
        let tall = Array2::from_shape_fn((65, 1), |(i, _)| if i == 0 { D::ONE } else { D::ZERO });
        let f_tall = tall.decimal_qr(&mut cx).unwrap();
        assert_eq!(f_tall.r()[(0, 0)].abs(), D::ONE);
        let wide_empty = Array2::from_elem((0, 65), D::ZERO);
        assert_eq!(wide_empty.decimal_qr(&mut cx).unwrap().r().dim(), (0, 65));
        for value in [
            D::new(1, 1025),
            D::new(1, -1025),
            "1".repeat(1025).parse().unwrap(),
        ] {
            let f = arr2(&[[value.clone()]]).decimal_qr(&mut cx).unwrap();
            assert_eq!(f.r()[(0, 0)].abs(), cx.round(&value));
        }
        let a = arr2(&[[d(3)]]);
        let mut huge = Context::new(1025).unwrap();
        let f = a.decimal_qr(&mut huge).unwrap();
        let x = f
            .least_squares(&arr1(&[d(1)]), &D::ZERO, &mut huge)
            .unwrap();
        assert_eq!(x[0].precision(), 1025);
        assert!(cx.status().contains(Status::INEXACT));
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix3, Matrix3x2, Vector3};

    use super::{Context, D, DecimalQr, Error, Q, d, line, small, verify};

    #[test]
    fn textbook_diagonal_and_wide_views() {
        let a = Matrix3::new(12, -51, 4, 6, 167, -68, -4, 24, -41).map(d);
        let mut cx = Context::new(26).unwrap();
        let f = a.decimal_qr(&mut cx).unwrap();
        verify(a.shape(), &a, &f);
        for (i, value) in [14, 175, 35].into_iter().enumerate() {
            small(f.r()[(i, i)].abs().to_rational().unwrap() - Q::from_integer(value));
        }
        let wide = a.view((1, 0), (2, 3));
        let f = wide.decimal_qr(&mut cx).unwrap();
        assert_eq!(f.q().shape(), (2, 2));
        assert_eq!(f.r().shape(), (2, 3));
        verify(wide.shape(), &wide, &f);
        assert_eq!(
            f.least_squares(&wide.column(0), &D::ZERO, &mut cx),
            Err(Error::Wide)
        );
    }

    #[test]
    fn static_line_and_dynamic_empty_shapes() {
        let a = Matrix3x2::new(1, 0, 1, 1, 1, 2).map(d);
        let b = Vector3::new(1, 2, 2).map(d);
        let mut cx = Context::new(26).unwrap();
        let f = a.decimal_qr(&mut cx).unwrap();
        verify(a.shape(), &a, &f);
        line(&f.least_squares(&b, &D::ZERO, &mut cx).unwrap());
        for (m, n) in [(0, 0), (3, 0), (0, 3)] {
            let f = DMatrix::from_element(m, n, D::ZERO)
                .decimal_qr(&mut cx)
                .unwrap();
            assert_eq!(f.q().shape(), (m, 0));
            assert_eq!(f.r().shape(), (0, n));
            if n == 0 {
                assert!(
                    f.least_squares(&DVector::from_element(m, D::ONE), &D::ZERO, &mut cx)
                        .unwrap()
                        .is_empty()
                );
            }
        }
    }
}
