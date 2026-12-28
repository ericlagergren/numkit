//! Exact diagnostics and known spectra of real Schur decompositions.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalSchur, RealSchur};

fn d(n: i128) -> D {
    D::new(n, 0)
}
fn abs(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}
fn close(x: &Q, y: i128, digits: i32) {
    assert!(
        abs(x - Q::from_integer(y)) < D::new(1, digits).to_rational().unwrap(),
        "{x} far from {y}"
    );
}

fn checked<
    M: Index<(usize, usize), Output = D>,
    A: DecimalSchur<Output = M> + Index<(usize, usize), Output = D>,
>(
    n: usize,
    a: &A,
    tolerance: &D,
    max_steps: usize,
    cx: &mut Context,
) -> RealSchur<M> {
    let result = a.decimal_schur(tolerance, max_steps, cx).unwrap();
    assert!(result.steps <= max_steps);
    let q = |i, j| result.q[(i, j)].to_rational().unwrap();
    let t = |i, j| result.t[(i, j)].to_rational().unwrap();
    let mut residual = Q::ZERO;
    let mut gram = Q::ZERO;
    let mut pairs = 0;
    for i in 0..n {
        if i > 0 && t(i, i - 1) != Q::ZERO {
            assert!(i == 1 || t(i - 1, i - 2) == Q::ZERO);
            let delta = t(i, i) - t(i - 1, i - 1);
            assert!(&delta * &delta + Q::from_integer(4) * t(i, i - 1) * t(i - 1, i) < Q::ZERO);
            pairs += 1;
        }
        for j in 0..n {
            if i > j + 1 {
                assert_eq!(t(i, j), Q::ZERO);
            }
            let mut error = Q::ZERO;
            let mut inner = if i == j { -Q::ONE } else { Q::ZERO };
            for k in 0..n {
                error += a[(i, k)].to_rational().unwrap() * q(k, j) - q(i, k) * t(k, j);
                inner += q(k, i) * q(k, j);
            }
            residual = residual.max(abs(error));
            gram = gram.max(abs(inner));
        }
    }
    assert_eq!(result.complex_pairs, pairs);
    assert_eq!(result.max_residual.to_rational().unwrap(), residual);
    assert_eq!(result.max_orthogonality_error.to_rational().unwrap(), gram);
    assert!(Q::from_integer(n as i128) * gram < Q::ONE);
    result
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::{Rounding, Status};
    use numkit_arrays::{HessenbergError, SchurError as Error};

    use super::{Context, D, DecimalSchur, Q, checked, close, d};

    #[test]
    fn isolated_pairs_and_higher_order_scaled_similarity() {
        let big = D::new(1, -40);
        let small = D::new(-1, 40);
        let a = arr2(&[[D::ONE, big.clone()], [small.clone(), D::ONE]]);
        let mut cx = Context::new(20).unwrap();
        let r = checked(2, &a, &D::new(1, 2), 0, &mut cx);
        assert_eq!(r.t, a);
        assert_eq!(r.complex_pairs, 1);
        assert_eq!(r.max_residual, D::ZERO);

        // Diagonally similar to I plus a skew tridiagonal with ±1.
        // Neither 10⁻⁴⁰ link can split. The eigenvalues are 1, 1 ± i√2.
        let a = arr2(&[
            [D::ONE, big.clone(), D::ZERO],
            [small.clone(), D::ONE, big],
            [D::ZERO, small, D::ONE],
        ]);
        let mut cx = Context::new(180).unwrap();
        let tol = D::new(1, 20);
        assert!(matches!(
            a.decimal_schur(&tol, 0, &mut cx),
            Err(Error::NoConvergence {
                steps: 0,
                start: 0,
                end: 3
            })
        ));
        let r = checked(3, &a, &tol, 256, &mut cx);
        assert_eq!(r.complex_pairs, 1);
        let k = usize::from(r.t[(1, 0)].is_zero());
        let t = |i, j| r.t[(i, j)].to_rational().unwrap();
        close(&t(2 - 2 * k, 2 - 2 * k), 1, 15);
        close(&(t(k, k) + t(k + 1, k + 1)), 2, 15);
        close(
            &(t(k, k) * t(k + 1, k + 1) - t(k + 1, k) * t(k, k + 1)),
            3,
            15,
        );
    }

    #[test]
    fn scaled_product_threshold_is_inclusive() {
        // For the trailing 2×2, |c| passes the first comparison up
        // to 0.05. The product comparison limits it further to 0.03.
        let mut a = arr2(&[[1, 0, 0], [1, 2, 1], [0, 0, 3]]).mapv(d);
        let mut cx = Context::new(16).unwrap();
        let tol = D::new(1, 2);
        a[(2, 1)] = D::new(301, 4);
        assert!(matches!(
            a.decimal_schur(&tol, 0, &mut cx),
            Err(Error::NoConvergence {
                steps: 0,
                start: 0,
                end: 3
            })
        ));
        a[(2, 1)] = D::new(3, 2);
        assert!(matches!(
            a.decimal_schur(&tol, 0, &mut cx),
            Err(Error::NoConvergence {
                steps: 0,
                start: 0,
                end: 2
            })
        ));
        let r = checked(3, &a, &tol, 1, &mut cx);
        assert_eq!(r.steps, 1);
        assert_eq!(r.t[(2, 1)], D::ZERO);
        assert!(r.max_residual > D::ZERO);
    }

    #[test]
    fn real_repeated_and_near_repeated_pairs() {
        let mut cx = Context::new(50).unwrap();
        let mut a = arr2(&[[3, -1], [1, 1]]).mapv(d);
        assert!(matches!(
            a.decimal_schur(&D::ZERO, 0, &mut cx),
            Err(Error::NoConvergence {
                steps: 0,
                start: 0,
                end: 2
            })
        ));
        let r = checked(2, &a, &D::ZERO, 1, &mut cx);
        assert_eq!(r.steps, 1);
        assert_eq!(r.complex_pairs, 0);
        close(&r.t[(0, 0)].to_rational().unwrap(), 2, 47);
        close(&r.t[(1, 1)].to_rational().unwrap(), 2, 47);
        // The working precision is 66. The exact discriminant must
        // still distinguish ±4×10⁻⁷⁰ from zero.
        a[(0, 1)] = format!("-0.{}", "9".repeat(70)).parse().unwrap();
        let near = checked(2, &a, &D::ZERO, 1, &mut cx);
        let gap = near.t[(0, 0)].to_rational().unwrap() - near.t[(1, 1)].to_rational().unwrap();
        close(&(gap * D::new(1, -35).to_rational().unwrap()), 2, 12);
        a[(0, 1)] = format!("-1.{}1", "0".repeat(69)).parse().unwrap();
        assert!(matches!(
            a.decimal_schur(&D::ZERO, 0, &mut cx),
            Err(Error::UnresolvedPair { start: 0 })
        ));
        let high = checked(2, &a, &D::ZERO, 0, &mut Context::new(80).unwrap());
        assert_eq!(high.complex_pairs, 1);
    }

    #[test]
    fn companion_cycle_needs_an_exceptional_shift() {
        // x⁴−1. Ordinary zero double shifts cycle on this permutation.
        let a = arr2(&[[0, 0, 0, 1], [1, 0, 0, 0], [0, 1, 0, 0], [0, 0, 1, 0]]).mapv(d);
        let tol = D::new(1, 27);
        let mut cx = Context::new(34).unwrap();
        assert!(matches!(
            a.decimal_schur(&tol, 9, &mut cx),
            Err(Error::NoConvergence {
                steps: 9,
                start: 0,
                end: 4
            })
        ));
        let r = checked(4, &a, &tol, 128, &mut cx);
        assert!(r.steps >= 10);
        assert_eq!(r.complex_pairs, 1);
        let t = |i, j| r.t[(i, j)].to_rational().unwrap();
        let k = (0..3).find(|&i| t(i + 1, i) != Q::ZERO).unwrap();
        close(&(t(k, k) + t(k + 1, k + 1)), 0, 24);
        close(
            &(t(k, k) * t(k + 1, k + 1) - t(k + 1, k) * t(k, k + 1)),
            1,
            24,
        );
        let mut singles: Vec<Q> = (0..4)
            .filter(|&i| i != k && i != k + 1)
            .map(|i| t(i, i))
            .collect();
        singles.sort();
        close(&singles[0], -1, 24);
        close(&singles[1], 1, 24);
    }

    #[test]
    fn strided_real_roots_and_deferred_traps() {
        // Companion of (x−1)(x−2)(x−3).
        let mut a = Array2::from_elem((6, 6), D::NAN);
        a.slice_mut(s![..;2,..;2])
            .assign(&arr2(&[[0, 0, 6], [1, 0, -11], [0, 1, 6]]).mapv(d));
        let view = a.slice(s![..;2,..;2]);
        let mut cx = Context::new(32)
            .unwrap()
            .with_traps(Status::INEXACT)
            .with_rounding(Rounding::Floor);
        cx.raise(Status::OVERFLOW);
        for v in [view, view.t()] {
            let r = checked(3, &v, &D::new(1, 28), 128, &mut cx);
            assert_eq!(r.complex_pairs, 0);
            assert!(r.max_residual < D::new(1, 24));
            let mut roots: Vec<Q> = (0..3).map(|i| r.t[(i, i)].to_rational().unwrap()).collect();
            roots.sort();
            for (x, expected) in roots.iter().zip(1..=3) {
                close(x, expected, 24);
            }
        }
        assert_eq!(cx.rounding, Rounding::Floor);
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW));
    }

    #[test]
    fn input_limits_and_empty_matrices() {
        let mut cx = Context::new(12).unwrap();
        let a = arr2(&[[D::ONE]]);
        for tol in [D::NAN, D::INFINITY, -D::ONE, D::ONE] {
            assert!(matches!(
                a.decimal_schur(&tol, 1, &mut cx),
                Err(Error::InvalidTolerance)
            ));
        }
        for (tol, steps) in [(D::new(1, 513), 0), (D::ZERO, 513)] {
            assert!(matches!(
                a.decimal_schur(&tol, steps, &mut cx),
                Err(Error::Hessenberg(HessenbergError::Limit))
            ));
        }
        let over = Array2::from_elem((17, 17), D::ZERO);
        assert!(matches!(
            over.decimal_schur(&D::ZERO, 1, &mut cx),
            Err(Error::Hessenberg(HessenbergError::Limit))
        ));
        let wide = Array2::from_elem((1, 2), D::ONE);
        assert!(matches!(
            wide.decimal_schur(&D::ZERO, 1, &mut cx),
            Err(Error::Hessenberg(HessenbergError::NonSquare { .. }))
        ));
        for n in [0, 1, 2, 16] {
            let z = Array2::from_elem((n, n), D::ZERO);
            let r = checked(n, &z, &D::new(0, i32::MIN), 512, &mut cx);
            assert_eq!(r.steps, 0);
            assert_eq!(r.t, z);
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3};

    use super::{Context, D, checked, close, d};

    #[test]
    fn orthogonal_similarity_and_singular_block() {
        let a = Matrix3::from_row_slice(&[0, -15, 20, 15, 32, 24, -20, 24, 18].map(d));
        let mut cx = Context::new(30).unwrap();
        let r = checked(3, &a, &D::ZERO, 0, &mut cx);
        assert_eq!(r.complex_pairs, 1);
        assert_eq!(r.max_residual, D::ZERO);
        assert_eq!(r.t[(2, 2)], d(50));
        let singular = DMatrix::from_row_slice(3, 3, &[0, 0, 0, 1, 0, -2, 0, 1, 3].map(d));
        let r = checked(3, &singular, &D::new(1, 24), 128, &mut cx);
        assert_eq!(r.complex_pairs, 0);
        let mut roots: Vec<_> = (0..3).map(|i| r.t[(i, i)].to_rational().unwrap()).collect();
        roots.sort();
        for (x, expected) in roots.iter().zip(0..=2) {
            close(x, expected, 20);
        }
    }
}
