//! Exact rational checks on the rounded Hessenberg similarity.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalHessenberg, Hessenberg};

fn d(n: i128) -> D {
    D::new(n, 0)
}

fn magnitude(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}

fn checked<
    M: Index<(usize, usize), Output = D>,
    A: DecimalHessenberg<Output = M> + Index<(usize, usize), Output = D>,
>(
    n: usize,
    a: &A,
    cx: &mut Context,
) -> Hessenberg<M> {
    let result = a.decimal_hessenberg(cx).unwrap();
    assert!(result.reflections <= n.saturating_sub(2));
    let q = |i, j| result.q[(i, j)].to_rational().unwrap();
    let h = |i, j| result.h[(i, j)].to_rational().unwrap();
    let mut residual = Q::ZERO;
    let mut gram = Q::ZERO;
    for i in 0..n {
        for j in 0..n {
            if i > j + 1 {
                assert_eq!(h(i, j), Q::ZERO);
            }
            let mut error = Q::ZERO;
            let mut inner = if i == j { -Q::ONE } else { Q::ZERO };
            for k in 0..n {
                error += a[(i, k)].to_rational().unwrap() * q(k, j) - q(i, k) * h(k, j);
                inner += q(k, i) * q(k, j);
            }
            residual = residual.max(magnitude(error));
            gram = gram.max(magnitude(inner));
        }
    }
    assert_eq!(result.max_residual.to_rational().unwrap(), residual);
    assert_eq!(result.max_orthogonality_error.to_rational().unwrap(), gram);
    assert!(Q::from_integer(n as i128) * gram < Q::ONE);
    result
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::{Rounding, Status};
    use numkit_arrays::HessenbergError as Error;

    use super::{Context, D, DecimalHessenberg, checked, d};

    #[test]
    fn rotation_plus_real_block_on_strided_views() {
        // Q = diag(1, [-3/5,4/5;4/5,3/5]) exposes 25i, −25i and 50.
        let mut padded = Array2::from_elem((6, 6), D::NAN);
        padded
            .slice_mut(s![..;2,..;2])
            .assign(&arr2(&[[0, -15, 20], [15, 32, 24], [-20, 24, 18]]).mapv(d));
        let a = padded.slice(s![..;2,..;2]);
        let mut cx = Context::new(24).unwrap();
        let t = arr2(&[[0, 25, 0], [-25, 0, 0], [0, 0, 50]]).mapv(d);
        for (x, expected) in [(a, t.view()), (a.t(), t.t())] {
            let r = checked(3, &x, &mut cx);
            assert_eq!(r.reflections, 1);
            assert_eq!(r.h, expected);
            assert_eq!(
                r.q,
                arr2(&[[10, 0, 0], [0, -6, 8], [0, 8, 6]]).mapv(|v| D::new(v, 1))
            );
            assert_eq!(r.max_residual, D::ZERO);
            assert_eq!(r.max_orthogonality_error, D::ZERO);
        }
    }

    #[test]
    fn split_survives_short_reflection() {
        let a = arr2(&[
            [0, -15, 20, 3, 5],
            [15, 32, 24, 2, 1],
            [-20, 24, 18, 7, 3],
            [0, 0, 0, 0, -1],
            [0, 0, 0, 1, 0],
        ])
        .mapv(d);
        let r = checked(5, &a, &mut Context::new(30).unwrap());
        assert_eq!(r.reflections, 1);
        assert_eq!(r.max_residual, D::ZERO);
        assert_eq!(r.h[(3, 2)], D::ZERO);
        assert_eq!(r.h.slice(s![3.., 3..]), a.slice(s![3.., 3..]));
        assert_eq!(r.q[(3, 3)], D::ONE);
        assert_eq!(r.q[(4, 4)], D::ONE);
    }

    #[test]
    fn hessenberg_and_empty_inputs_need_no_transform() {
        for n in [0, 1, 2, 6, 32] {
            // Companion form with a wide quantum on the zeros.
            let a = Array2::from_shape_fn((n, n), |(i, j)| {
                if j + 1 == n {
                    d(-(i as i128) - 1)
                } else if i == j + 1 {
                    D::ONE
                } else {
                    D::new(0, i32::MIN)
                }
            });
            let r = checked(n, &a, &mut Context::new(8).unwrap());
            assert_eq!(r.reflections, 0);
            assert_eq!(r.h, a);
            assert_eq!(r.q.dim(), (n, n));
            for ((i, j), x) in r.q.indexed_iter() {
                assert_eq!(*x, if i == j { D::ONE } else { D::ZERO });
            }
        }
    }

    #[test]
    fn rounded_nonsymmetric_nilpotent_and_symmetric_inputs() {
        let mut cx = Context::new(18)
            .unwrap()
            .with_traps(Status::INEXACT)
            .with_rounding(Rounding::Ceiling);
        cx.raise(Status::OVERFLOW);
        // A = u vᵀ with vᵀu = 0, so A² = 0.
        let nilpotent = arr2(&[[1, -2, 1], [1, -2, 1], [1, -2, 1]]).mapv(d);
        let r = checked(3, &nilpotent, &mut cx);
        assert_eq!(r.reflections, 1);
        assert!(r.max_residual > D::ZERO && r.max_residual < D::new(1, 15));
        assert!(cx.status().contains(Status::INEXACT | Status::OVERFLOW));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.rounding, Rounding::Ceiling);
        let symmetric = arr2(&[[3, 0, 4, 5], [0, 2, 1, 0], [4, 1, 3, 8], [5, 0, 8, 9]]).mapv(d);
        let t = checked(4, &symmetric, &mut cx);
        assert_eq!(t.reflections, 2);
        assert!(t.max_residual < D::new(1, 15));
        assert!(t.h[(0, 2)].abs() < D::new(1, 25));
        assert!(t.h[(0, 3)].abs() < D::new(1, 25));
    }

    #[test]
    fn shape_range_and_precision_failures() {
        let mut cx = Context::new(20).unwrap();
        assert!(matches!(
            Array2::from_elem((2, 3), D::ZERO).decimal_hessenberg(&mut cx),
            Err(Error::NonSquare {
                rows: 2,
                columns: 3
            })
        ));
        for x in [D::NAN, D::INFINITY] {
            assert!(matches!(
                arr2(&[[x]]).decimal_hessenberg(&mut cx),
                Err(Error::NonFinite)
            ));
        }
        for x in [
            D::new(1, -513),
            D::new(-1, 513),
            "1".repeat(513).parse().unwrap(),
        ] {
            let r = arr2(&[[x.clone()]]).decimal_hessenberg(&mut cx).unwrap();
            assert_eq!(r.h[(0, 0)], cx.round(&x));
        }
        let z33 = Array2::from_elem((33, 33), D::ZERO);
        let r33 = z33.decimal_hessenberg(&mut cx).unwrap();
        assert_eq!(r33.h, z33);
        let r513 = arr2(&[[D::ONE]])
            .decimal_hessenberg(&mut Context::new(513).unwrap())
            .unwrap();
        assert_eq!(r513.h[(0, 0)], D::ONE);
        let low = Array2::from_shape_fn((9, 9), |(_, j)| if j == 0 { D::ONE } else { D::ZERO });
        assert!(matches!(
            low.decimal_hessenberg(&mut Context::new(1).unwrap()),
            Err(Error::UnresolvedBasis)
        ));
        let r = checked(9, &low, &mut cx);
        assert!(r.max_orthogonality_error < D::new(1, 18));
    }

    #[test]
    fn extreme_scale_and_final_underflow() {
        let mut a = arr2(&[[1, 0, 0], [1, 1, 0], [1, 0, 1]]).mapv(d);
        let mut narrow = Context::new(2).unwrap().with_exponents(0, 0).unwrap();
        assert!(
            matches!(a.decimal_hessenberg(&mut narrow),Err(Error::Arithmetic(s)) if s.contains(Status::UNDERFLOW))
        );
        assert!(narrow.status().contains(Status::UNDERFLOW));
        a[(1, 0)] = D::new(1, -512);
        a[(2, 0)] = D::new(-1, 512);
        let r = checked(3, &a, &mut Context::new(512).unwrap());
        assert!(r.h[(1, 0)].is_sign_negative());
        assert_ne!(r.q[(2, 1)], D::ZERO);
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3};

    use super::{Context, D, checked, d};
    #[test]
    fn static_and_dynamic_views() {
        let a = Matrix3::from_row_slice(&[0, -15, 20, 15, 32, 24, -20, 24, 18].map(d));
        let mut cx = Context::new(30).unwrap();
        let r = checked(3, &a, &mut cx);
        assert_eq!(r.h[(1, 0)], d(-25));
        assert_eq!(r.max_residual, D::ZERO);
        let a = DMatrix::from_fn(8, 8, |i, j| d(((i * 31 + j * 37 + i * j) % 17) as i128 - 8));
        let view = a.view((1, 2), (6, 6));
        let r = checked(6, &view, &mut cx);
        assert_eq!(r.q.shape(), (6, 6));
        assert_eq!(r.h.shape(), (6, 6));
        assert_eq!(r.reflections, 4);
        assert!(r.max_residual < D::new(1, 27));
        let empty = DMatrix::from_element(0, 0, D::ZERO);
        assert_eq!(checked(0, &empty, &mut cx).h.shape(), (0, 0));
    }
}
