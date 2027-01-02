//! Exact rational checks of compact singular value decompositions.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalSvd, Svd, SvdError as Error};

fn d(n: i128) -> D {
    D::new(n, 0)
}

type MatrixIndex = (usize, usize);

fn magnitude(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}

fn orthogonality(m: usize, r: usize, q: &impl Index<MatrixIndex, Output = D>) -> Q {
    let q = |i, j| q[(i, j)].to_rational().unwrap();
    let mut max = Q::ZERO;
    for i in 0..r {
        for j in 0..r {
            let mut dot = if i == j { -Q::ONE } else { Q::ZERO };
            for k in 0..m {
                dot += q(k, i) * q(k, j);
            }
            max = max.max(magnitude(dot));
        }
    }
    max
}

fn verify(
    (m, n): MatrixIndex,
    a: &impl Index<MatrixIndex, Output = D>,
    svd: &Svd<impl Index<MatrixIndex, Output = D>>,
) {
    let mut max = Q::ZERO;
    for i in 0..m {
        for j in 0..n {
            let mut error = -a[(i, j)].to_rational().unwrap();
            for (k, value) in svd.singular_values.iter().enumerate() {
                error += svd.u[(i, k)].to_rational().unwrap()
                    * value.to_rational().unwrap()
                    * svd.v[(j, k)].to_rational().unwrap();
            }
            max = max.max(magnitude(error));
        }
    }
    let r = svd.singular_values.len();
    assert_eq!(svd.max_residual.to_rational().unwrap(), max);
    assert_eq!(
        svd.max_u_orthogonality_error.to_rational().unwrap(),
        orthogonality(m, r, &svd.u)
    );
    assert_eq!(
        svd.max_v_orthogonality_error.to_rational().unwrap(),
        orthogonality(n, r, &svd.v)
    );
    assert!(svd.singular_values.windows(2).all(|x| x[0] >= x[1]));
    assert!(svd.singular_values.iter().all(|s| s > &D::ZERO));
}

// The two singular values of [[1,1],[0,1]] are φ and 1/φ.
fn golden(result: &Svd<impl Index<MatrixIndex, Output = D>>) {
    assert_eq!(result.singular_values.len(), 2);
    let x = result.singular_values[0].to_rational().unwrap();
    let y = result.singular_values[1].to_rational().unwrap();
    let tol = Q::new(1, 10_u128.pow(23)).unwrap();
    assert!(magnitude(&x * &x - &x - Q::ONE) < tol);
    assert!(magnitude(&x * &y - Q::ONE) < tol);
    assert!(result.max_residual < D::new(1, 23));
    assert!(result.max_u_orthogonality_error < D::new(1, 23));
    assert!(result.max_v_orthogonality_error < D::new(1, 23));
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::{Rounding, Status};

    use super::{Context, D, DecimalSvd, Error, Q, d, golden, magnitude, verify};

    #[test]
    fn strided_tall_and_wide_transpose() {
        let mut a = Array2::from_elem((6, 4), D::NAN);
        a.slice_mut(s![..;2,..;2])
            .assign(&arr2(&[[1, 1], [0, 1], [0, 0]]).mapv(d));
        let mut cx = Context::new(28).unwrap().with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let view = a.slice(s![..;2,..;2]);
        for input in [view, view.t()] {
            let r = input
                .decimal_svd(&D::new(1, 28), &D::ZERO, 8, &mut cx)
                .unwrap();
            golden(&r);
            verify(input.dim(), &input, &r);
            assert_eq!(r.u.dim(), (input.nrows(), 2));
            assert_eq!(r.v.dim(), (input.ncols(), 2));
            assert_eq!((r.sweeps, r.rotations), (1, 1));
        }
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW | Status::INEXACT));
    }

    fn reflection(n: usize) -> (i128, Array2<i128>) {
        let u = |i: usize| i as i128 + 1;
        let h: i128 = (0..n).map(|i| u(i) * u(i)).sum();
        // H = h I − 2 u uᵀ with Hᵀ H = h² I.
        (
            h,
            Array2::from_shape_fn((n, n), |(i, j)| {
                if i == j {
                    h - 2 * u(i) * u(j)
                } else {
                    -2 * u(i) * u(j)
                }
            }),
        )
    }

    #[test]
    fn known_integer_spectra_and_deficient_rank() {
        let mut cx = Context::new(32).unwrap();
        for m in 1..=6 {
            for n in 1..=6 {
                let k = m.min(n);
                let (h, left) = reflection(m);
                let (g, right) = reflection(n);
                let values = [1_i128, -1, 0, 4, 2, 2];
                let a = Array2::from_shape_fn((m, n), |(i, j)| {
                    d((0..k)
                        .map(|l| left[(i, l)] * values[l] * right[(j, l)])
                        .sum())
                });
                let mut expected: Vec<_> = values[..k]
                    .iter()
                    .filter(|&&x| x != 0)
                    .map(|x| h * g * x.abs())
                    .collect();
                expected.sort_by(|a, b| b.cmp(a));
                let result = a
                    .decimal_svd(&D::new(1, 28), &D::new(1, 26), 32, &mut cx)
                    .unwrap();
                let r = expected.len();
                assert_eq!(result.singular_values.len(), r);
                assert_eq!(result.u.dim(), (m, r));
                assert_eq!(result.v.dim(), (n, r));
                for (x, y) in result.singular_values.iter().zip(expected) {
                    let diff = x.to_rational().unwrap() - Q::from_integer(y);
                    assert!(magnitude(diff) < Q::new(1, 10_u128.pow(21)).unwrap());
                }
                assert!(result.max_residual < D::new(1, 21));
                assert!(result.max_u_orthogonality_error < D::new(1, 24));
                assert!(result.max_v_orthogonality_error < D::new(1, 24));
                assert!(result.max_correlation <= D::new(1, 28));
                verify(a.dim(), &a, &result);
            }
        }
    }

    #[test]
    fn tiny_singular_value_survives_direct_rotation() {
        // Each diagonal of Aᵀ A is 1 + ε². At this precision it would
        // round to one and the smaller eigenvalue would disappear.
        let epsilon = D::new(1, 30);
        let a = arr2(&[
            [d(1), d(1)],
            [epsilon.clone(), D::ZERO],
            [D::ZERO, epsilon.clone()],
        ]);
        let mut cx = Context::new(24).unwrap();
        let result = a.decimal_svd(&D::new(1, 23), &D::ZERO, 2, &mut cx).unwrap();
        assert_eq!(result.singular_values[1], epsilon);
        assert!(result.max_residual < D::new(1, 22));
        verify(a.dim(), &a, &result);
        let truncated = a
            .decimal_svd(&D::new(1, 23), &D::new(1, 25), 2, &mut cx)
            .unwrap();
        assert_eq!(truncated.singular_values.len(), 1);
        verify(a.dim(), &a, &truncated);
    }

    #[test]
    fn cutoff_and_zero_dimensions() {
        let mut cx = Context::DEFAULT;
        for (m, n) in [(0, 0), (3, 0), (0, 3), (3, 4)] {
            let a = Array2::from_elem((m, n), D::ZERO);
            let result = a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut cx).unwrap();
            assert!(result.singular_values.is_empty());
            assert_eq!(result.u.dim(), (m, 0));
            assert_eq!(result.v.dim(), (n, 0));
            verify(a.dim(), &a, &result);
        }
        let a = arr2(&[[1, 0], [0, 2]]).mapv(d);
        for (cutoff, expected) in [(1, vec![d(2)]), (2, vec![])] {
            let result = a.decimal_svd(&D::ZERO, &d(cutoff), 0, &mut cx).unwrap();
            assert_eq!(result.singular_values, expected);
            assert_eq!(result.max_residual, d(cutoff));
            verify(a.dim(), &a, &result);
        }
        let duplicate = arr2(&[[1, 1], [2, 2]]).mapv(d);
        let compact = duplicate
            .decimal_svd(&D::ZERO, &D::ZERO, 1, &mut cx)
            .unwrap();
        assert_eq!(compact.singular_values.len(), 1);
        verify(duplicate.dim(), &duplicate, &compact);
    }

    #[test]
    fn sweep_budget_and_preflight() {
        let a = arr2(&[[2, -1, 0], [-1, 2, -1], [0, -1, 2]]).mapv(d);
        let mut cx = Context::DEFAULT;
        for tol in [d(-1), d(1), D::NAN, D::INFINITY] {
            assert_eq!(
                a.decimal_svd(&tol, &D::ZERO, 1, &mut cx).unwrap_err(),
                Error::InvalidTolerance
            );
        }
        for cutoff in [d(-1), D::NAN, D::INFINITY] {
            assert_eq!(
                a.decimal_svd(&D::ZERO, &cutoff, 1, &mut cx).unwrap_err(),
                Error::InvalidCutoff
            );
        }
        for x in [D::NAN, D::INFINITY] {
            assert_eq!(
                arr2(&[[x]])
                    .decimal_svd(&D::ZERO, &D::ZERO, 1, &mut cx)
                    .unwrap_err(),
                Error::NonFinite
            );
        }
        let tall = Array2::from_shape_fn((17, 1), |(i, _)| if i == 0 { D::ONE } else { D::ZERO });
        assert_eq!(
            tall.decimal_svd(&D::ZERO, &D::ZERO, 1, &mut cx)
                .unwrap()
                .singular_values,
            [D::ONE]
        );
        let wide_empty = Array2::from_elem((0, 17), D::ZERO);
        assert!(
            wide_empty
                .decimal_svd(&D::ZERO, &D::ZERO, 1, &mut cx)
                .unwrap()
                .singular_values
                .is_empty()
        );
        for value in [
            D::new(1, 513),
            D::new(1, -513),
            "8".repeat(513).parse().unwrap(),
        ] {
            let r = arr2(&[[value.clone()]])
                .decimal_svd(&D::ZERO, &D::ZERO, 1, &mut cx)
                .unwrap();
            assert_eq!(r.singular_values, [cx.round(&value)]);
        }
        let err65 = a.decimal_svd(&D::ZERO, &D::ZERO, 65, &mut cx).unwrap_err();
        assert!(matches!(err65, Error::NoConvergence { sweeps: 65, .. }));
        let mut huge = Context::new(513).unwrap();
        let r513 = arr2(&[[d(3)]])
            .decimal_svd(&D::ZERO, &D::ZERO, 1, &mut huge)
            .unwrap();
        assert_eq!(r513.singular_values, [d(3)]);
        assert!(cx.status().contains(Status::INEXACT));
        for budget in 0..=1 {
            let err = a
                .decimal_svd(&D::new(1, 20), &D::ZERO, budget, &mut cx)
                .unwrap_err();
            assert!(
                matches!(err, Error::NoConvergence{sweeps,max_correlation} if sweeps==budget && max_correlation>D::new(1,20))
            );
        }
        assert!(cx.status().contains(Status::INEXACT));
    }

    #[test]
    fn extreme_scales_and_final_rounding() {
        let mut cx = Context::new(24).unwrap().with_exponents(-400, 400).unwrap();
        let a = arr2(&[[D::new(-3, 400), d(0)], [d(0), D::new(4, -400)]]);
        let result = a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut cx).unwrap();
        assert_eq!(result.singular_values, [D::new(4, -400), D::new(3, 400)]);
        verify(a.dim(), &a, &result);
        let a = arr2(&[[D::new(-1234, 3)]]);
        let mut up = Context::new(3).unwrap().with_rounding(Rounding::Ceiling);
        let result = a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut up).unwrap();
        assert_eq!(result.singular_values, [D::new(124, 2)]);
        assert_eq!(result.max_residual, D::new(6, 3));
        verify(a.dim(), &a, &result);
        for (scale, flag) in [(10, Status::UNDERFLOW), (-10, Status::OVERFLOW)] {
            let mut tiny = Context::new(2)
                .unwrap()
                .with_exponents(-1, 1)
                .unwrap()
                .with_rounding(Rounding::Down);
            let a = arr2(&[[D::new(1, scale)]]);
            let error = a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut tiny).unwrap_err();
            assert!(matches!(error, Error::Arithmetic(status) if status.contains(flag)));
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3x2};

    use super::{Context, D, DecimalSvd, Error, d, golden, verify};

    #[test]
    fn static_and_dynamic_views() {
        let mut cx = Context::new(28).unwrap();
        let a = Matrix3x2::new(1, 1, 0, 1, 0, 0).map(d);
        let f = a
            .view((0, 0), (3, 2))
            .decimal_svd(&D::new(1, 28), &D::ZERO, 8, &mut cx)
            .unwrap();
        golden(&f);
        verify(a.shape(), &a, &f);
        let b = a.transpose();
        let f = b.decimal_svd(&D::new(1, 28), &D::ZERO, 8, &mut cx).unwrap();
        golden(&f);
        verify(b.shape(), &b, &f);
        assert!(matches!(
            a.decimal_svd(&D::ZERO, &D::ZERO, 0, &mut cx),
            Err(Error::NoConvergence { .. })
        ));
        for (m, n) in [(0, 0), (3, 0), (0, 3), (2, 3)] {
            let empty = DMatrix::from_element(m, n, D::ZERO)
                .decimal_svd(&D::ZERO, &D::ZERO, 0, &mut cx)
                .unwrap();
            assert_eq!(empty.u.shape(), (m, 0));
            assert_eq!(empty.v.shape(), (n, 0));
        }
    }
}
