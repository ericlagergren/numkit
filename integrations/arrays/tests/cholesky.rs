//! Check both array adapters against exact rational arithmetic.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{CholeskyError as Error, DecimalCholesky, SolveError};

fn d(n: i128) -> D {
    D::new(n, 0)
}

fn check_residuals(
    lower: &impl Index<(usize, usize), Output = D>,
    x: &impl Index<usize, Output = D>,
) {
    // A is the 1D second-difference matrix. Check L Lᵀ and A x
    // independently using exact rational sums and products.
    let q = |z: &D| z.to_rational().unwrap();
    let tolerance = Q::new(1, 10_u128.pow(22)).unwrap();
    let small = |r: Q| assert!(r < tolerance && r > -&tolerance, "{r}");
    for i in 0_usize..3 {
        let mut b = Q::ZERO;
        for j in 0..3 {
            let a = Q::from_integer(match i.abs_diff(j) {
                0 => 2,
                1 => -1,
                _ => 0,
            });
            let mut sum = Q::ZERO;
            for k in 0..3 {
                sum += q(&lower[(i, k)]) * q(&lower[(j, k)]);
            }
            small(sum - &a);
            b += a * q(&x[j]);
        }
        small(b - Q::from_integer(i128::from(i == 0)));
        // The first column of the analytic inverse is (3,2,1) / 4.
        small(q(&x[i]) - Q::new(3 - i as i128, 4).unwrap());
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};
    use numkit::{Rational as Q, Rounding, Status};
    use numkit_arrays::ExactSolve;

    use super::{Context, D, DecimalCholesky, Error, SolveError, check_residuals, d};

    #[test]
    fn compare_gram_systems_to_exact_elimination() {
        // G Gᵀ + I is positive definite for every generated integer G.
        let mut state = 73481_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            i128::from((state >> 32) % 11) - 5
        };
        let epsilon = Q::new(1, 10_u128.pow(20)).unwrap();
        for n in 1..=6 {
            for _ in 0..8 {
                let g = Array2::from_shape_fn((n, n), |_| next());
                let a = Array2::from_shape_fn((n, n), |(i, j)| {
                    (0..n).map(|k| g[(i, k)] * g[(j, k)]).sum::<i128>() + i128::from(i == j)
                });
                let b = Array1::from_shape_fn(n, |_| next());
                let y = a
                    .mapv(Q::from_integer)
                    .exact_solve(&b.mapv(Q::from_integer))
                    .unwrap();
                let mut cx = Context::new(26).unwrap();
                let f = a.mapv(d).decimal_cholesky(&mut cx).unwrap();
                let x = f.solve(&b.mapv(d), &mut cx).unwrap();
                for (u, v) in x.iter().zip(&y) {
                    let diff = u.to_rational().unwrap() - v;
                    assert!(diff > -&epsilon && diff < epsilon);
                }
            }
        }
    }

    #[test]
    fn strided_matrix_and_two_right_hand_sides() {
        let dense = arr2(&[[2, -1, 0], [-1, 2, -1], [0, -1, 2]]).mapv(d);
        let mut padded = Array2::from_elem((6, 6), D::NAN);
        padded.slice_mut(s![..;2,..;2]).assign(&dense);
        let rhs = arr1(&[D::ZERO, D::NAN, D::ZERO, D::NAN, D::ONE]);
        let mut cx = Context::new(25).unwrap().with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let f = padded
            .slice(s![..;2,..;2])
            .decimal_cholesky(&mut cx)
            .unwrap();
        assert!(cx.status().contains(Status::OVERFLOW | Status::INEXACT));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        let x = f.solve(&rhs.slice(s![..;-2]), &mut cx).unwrap();
        check_residuals(f.lower(), &x);
        let reverse = f.solve(&rhs.slice(s![..;2]), &mut cx).unwrap();
        let tolerance = D::new(1, 22);
        for i in 0..3 {
            assert!(cx.sub(&x[i], &reverse[2 - i]).abs() < tolerance);
        }
    }

    #[test]
    fn tiny_positive_pivot_and_exact_singular_decision() {
        let mut cx = Context::new(2).unwrap();
        let mut a = arr2(&[[1, 1], [1, 1]]).mapv(d);
        a[(1, 1)] = format!("1.{}1", "0".repeat(39)).parse().unwrap();
        let f = a.decimal_cholesky(&mut cx).unwrap();
        assert_eq!(f.lower()[(1, 1)], D::new(1, 20));
        assert_eq!(
            f.solve(&arr1(&[D::ZERO, D::new(1, 40)]), &mut cx).unwrap(),
            arr1(&[d(-1), d(1)])
        );
        cx.clear_status();
        for values in [[[2, 2], [2, 2]], [[1, 2], [2, 1]], [[1, 0], [0, 0]]] {
            let bad = arr2(&values).mapv(d);
            assert_eq!(
                bad.decimal_cholesky(&mut cx).unwrap_err(),
                Error::NotPositiveDefinite { column: 1 }
            );
        }
        assert!(cx.status().is_empty());
    }

    #[test]
    fn directed_negative_entries_and_close_root_midpoints() {
        let mut cx = Context::new(2).unwrap();
        let a = arr2(&[[d(1), D::new(-125, 2)], [D::new(-125, 2), d(3)]]);
        for (mode, expected) in [
            (Rounding::HalfCeiling, -12),
            (Rounding::HalfFloor, -13),
            (Rounding::Ceiling, -12),
            (Rounding::Floor, -13),
        ] {
            cx.rounding = mode;
            assert_eq!(
                a.decimal_cholesky(&mut cx).unwrap().lower()[(1, 0)],
                D::new(expected, 1)
            );
        }
        cx.rounding = Rounding::HalfEven;
        for (text, expected) in [
            ("1.5624999999999999999", 12),
            ("1.5625", 12),
            ("1.5625000000000000001", 13),
        ] {
            let x = arr2(&[[text.parse::<D>().unwrap()]]);
            assert_eq!(
                x.decimal_cholesky(&mut cx).unwrap().lower()[(0, 0)],
                D::new(expected, 1)
            );
        }
    }

    #[test]
    fn reject_bad_shapes_and_operands_before_arithmetic() {
        let mut cx = Context::DEFAULT;
        let empty = Array2::from_elem((0, 0), D::NAN)
            .decimal_cholesky(&mut cx)
            .unwrap();
        assert!(empty.lower().is_empty());
        assert!(
            empty
                .solve(&Array1::from_vec(vec![]), &mut cx)
                .unwrap()
                .is_empty()
        );
        let rectangular = Array2::from_elem((2, 3), D::NAN);
        assert_eq!(
            rectangular.decimal_cholesky(&mut cx).unwrap_err(),
            Error::Shape(SolveError::NonSquare {
                rows: 2,
                columns: 3
            })
        );
        let mut a = arr2(&[[1, 0], [1, 2]]).mapv(d);
        assert_eq!(
            a.decimal_cholesky(&mut cx).unwrap_err(),
            Error::NotSymmetric { row: 1, column: 0 }
        );
        a[(0, 1)] = D::INFINITY;
        assert_eq!(a.decimal_cholesky(&mut cx).unwrap_err(), Error::NonFinite);
        a[(0, 1)] = D::ONE;
        let f = a.decimal_cholesky(&mut cx).unwrap();
        assert_eq!(
            f.solve(&arr1(&[D::NAN]), &mut cx),
            Err(Error::Shape(SolveError::Length {
                expected: 2,
                actual: 1
            }))
        );
        assert_eq!(
            f.solve(&arr1(&[D::ONE, D::NAN]), &mut cx),
            Err(Error::NonFinite)
        );
        assert!(cx.status().is_empty());
    }

    #[test]
    fn past_old_limits_and_exponent_bounds() {
        let mut cx = Context::DEFAULT;
        let big = D::new(1, -1024);
        let tiny = D::new(1, 1024);
        // The second exact pivot is 1 - 10^-3072 (> 8192 bits).
        let growth = arr2(&[[big, tiny.clone()], [tiny, D::ONE]]);
        let f_growth = growth.decimal_cholesky(&mut cx).unwrap();
        assert_eq!(f_growth.lower()[(0, 0)], D::new(1, -512));
        let diag33 = Array2::from_shape_fn((33, 33), |(i, j)| if i == j { d(4) } else { D::ZERO });
        let f33 = diag33.decimal_cholesky(&mut cx).unwrap();
        assert_eq!(f33.lower()[(32, 32)], d(2));
        for exp in [-1026, 1026] {
            let f = arr2(&[[D::new(1, exp)]]).decimal_cholesky(&mut cx).unwrap();
            assert_eq!(f.lower()[(0, 0)], D::new(1, exp / 2));
        }
        assert!(cx.status().contains(Status::INEXACT));
        let mut huge = Context::new(1025).unwrap();
        let f_huge = arr2(&[[d(2)]]).decimal_cholesky(&mut huge).unwrap();
        assert_eq!(f_huge.lower()[(0, 0)].precision(), 1025);
        for (exp, flag) in [(10, Status::UNDERFLOW), (-10, Status::OVERFLOW)] {
            let mut narrow = Context::new(2)
                .unwrap()
                .with_exponents(-1, 1)
                .unwrap()
                .with_rounding(Rounding::Down);
            let result = arr2(&[[D::new(1, exp)]]).decimal_cholesky(&mut narrow);
            assert!(matches!(result, Err(Error::Arithmetic(flags)) if flags.contains(flag)));
            assert!(narrow.status().contains(flag));
        }
    }

    #[test]
    fn zero_five_up_rejects_schur_overflow_and_underflow() {
        for (a, flag) in [
            (
                arr2(&[
                    [D::new(1, -2), D::new(1, -10)],
                    [D::new(1, -10), D::new(1, -20)],
                ]),
                Status::OVERFLOW,
            ),
            (
                arr2(&[
                    [D::new(1, -1), D::new(1, 10)],
                    [D::new(1, 10), D::new(1, 0)],
                ]),
                Status::UNDERFLOW,
            ),
        ] {
            let mut narrow = Context::new(2)
                .unwrap()
                .with_exponents(-1, 1)
                .unwrap()
                .with_rounding(Rounding::ZeroFiveUp);
            let result = a.decimal_cholesky(&mut narrow);
            assert!(
                matches!(result, Err(Error::Arithmetic(flags)) if flags.contains(flag)),
                "expected {flag:?}, got {result:?}"
            );
            assert!(narrow.status().contains(flag));
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix3, Vector3};

    use super::{Context, D, DecimalCholesky, Error, SolveError, check_residuals, d};

    #[test]
    fn static_and_dynamic_factors() {
        let mut cx = Context::new(25).unwrap();
        let a = Matrix3::new(2, -1, 0, -1, 2, -1, 0, -1, 2).map(d);
        let f = a.decimal_cholesky(&mut cx).unwrap();
        check_residuals(
            f.lower(),
            &f.solve(&Vector3::new(d(1), d(0), d(0)), &mut cx).unwrap(),
        );
        let a = DMatrix::from_row_slice(3, 3, &[4, 12, -16, 12, 37, -43, -16, -43, 98]).map(d);
        let f = a.view((0, 0), (3, 3)).decimal_cholesky(&mut cx).unwrap();
        let expected = Matrix3::new(2, 0, 0, 6, 1, 0, -8, 5, 3).map(d);
        assert_eq!(*f.lower(), expected);
        assert_eq!(
            f.solve(&a.column(0), &mut cx).unwrap(),
            Vector3::new(d(1), d(0), d(0))
        );
        let empty = DMatrix::from_element(0, 0, D::ZERO)
            .decimal_cholesky(&mut cx)
            .unwrap();
        assert!(
            empty
                .solve(&DVector::from_vec(vec![]), &mut cx)
                .unwrap()
                .is_empty()
        );
        assert!(matches!(
            f.solve(&DVector::from_vec(vec![]), &mut cx),
            Err(Error::Shape(SolveError::Length { .. }))
        ));
    }
}
