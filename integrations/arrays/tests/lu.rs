//! Compare both adapter paths to exact arithmetic over rational values.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalLu, Lu, LuError as Error, SolveError};

fn d(n: i128) -> D {
    D::new(n, 0)
}

const A: [[i128; 3]; 3] = [[1, 1, 1], [8, 2, 0], [2, 9, 1]];
const B: [i128; 3] = [2, 4, -13];

fn check_swaps(f: &Lu<impl Index<(usize, usize), Output = D>>, x: &impl Index<usize, Output = D>) {
    let q = |i, j| f.packed()[(i, j)].to_rational().unwrap();
    assert_eq!(f.permutation(), &[1, 2, 0]);
    let tol = Q::new(1, 10_u128.pow(20)).unwrap();
    let small = |r: Q| assert!(r < tol && r > -&tol, "{r}");
    for i in 0..3 {
        let mut b = Q::ZERO;
        for j in 0..3 {
            let mut product = Q::ZERO;
            for k in 0..=i.min(j) {
                let l = if k == i { Q::ONE } else { q(i, k) };
                product += l * q(k, j);
            }
            small(product - Q::from_integer(A[f.permutation()[i]][j]));
            b += Q::from_integer(A[i][j]) * x[j].to_rational().unwrap();
        }
        small(b - Q::from_integer(B[i]));
        small(x[i].to_rational().unwrap() - Q::from_integer([1, -2, 3][i]));
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr1, arr2, s};
    use numkit::{Rounding, Status};
    use numkit_arrays::ExactSolve;

    use super::{A, B, Context, D, DecimalLu, Error, Q, SolveError, check_swaps, d};

    #[test]
    fn strided_inputs_reused_after_multiple_exchanges() {
        let mut padded = Array2::from_elem((6, 6), D::NAN);
        padded.slice_mut(s![..;2,..;2]).assign(&arr2(&A).mapv(d));
        let a = padded.slice(s![..;2,..;2]);
        let rhs = arr1(&[B[2], 0, B[1], 0, B[0]]).mapv(d);
        let mut cx = Context::new(24).unwrap().with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let f = a.decimal_lu(&mut cx).unwrap();
        let x = f.solve(&rhs.slice(s![..;-2]), &mut cx).unwrap();
        check_swaps(&f, &x);
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW | Status::INEXACT));
        let unit = f.solve(&a.column(0), &mut cx).unwrap();
        assert_eq!(unit, arr1(&[d(1), d(0), d(0)]));
        assert_eq!(a, arr2(&A).mapv(d));
    }

    #[test]
    fn generated_systems_match_exact_elimination() {
        let mut state = 98171_u64;
        let mut next = || {
            state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
            i128::from((state >> 32) % 13) - 6
        };
        let tol = Q::new(1, 10_u128.pow(20)).unwrap();
        for n in 1..=6 {
            for shift in 0..8 {
                // A row permutation of a strictly diagonally dominant matrix.
                let a =
                    Array2::from_shape_fn(
                        (n, n),
                        |(i, j)| if (i + shift) % n == j { 40 } else { next() },
                    );
                let b = Array1::from_shape_fn(n, |_| next());
                let reference = a
                    .mapv(Q::from_integer)
                    .exact_solve(&b.mapv(Q::from_integer))
                    .unwrap();
                let mut cx = Context::new(26).unwrap();
                let f = a.mapv(d).decimal_lu(&mut cx).unwrap();
                let x = f.solve(&b.mapv(d), &mut cx).unwrap();
                for (u, v) in x.iter().zip(&reference) {
                    let diff = u.to_rational().unwrap() - v;
                    assert!(diff > -&tol && diff < tol);
                }
            }
        }
    }

    #[test]
    fn fused_update_keeps_small_pivot_and_ties_choose_first() {
        let mut cx = Context::new(3).unwrap();
        let a = arr2(&[[100, 101], [99, 100]]).mapv(d);
        let f = a.decimal_lu(&mut cx).unwrap();
        // 100 - 0.99 * 101 is 0.01, but the separately rounded product is 100.
        assert_eq!(f.packed()[(1, 1)], D::new(1, 2));
        let tie = arr2(&[[D::new(-10, 1), d(1)], [d(1), d(1)]]);
        assert_eq!(tie.decimal_lu(&mut cx).unwrap().permutation(), &[0, 1]);
        let negative = arr2(&[[1, 2], [-4, 3]]).mapv(d);
        assert_eq!(negative.decimal_lu(&mut cx).unwrap().permutation(), &[1, 0]);
    }

    #[test]
    fn precision_changes_a_nearly_singular_system() {
        let mut a = arr2(&[[1, 1], [1, 1]]).mapv(d);
        a[(1, 1)] = "1.000000000000001".parse().unwrap();
        let mut low = Context::new(10).unwrap();
        assert_eq!(
            a.decimal_lu(&mut low).unwrap_err(),
            Error::ZeroPivot { column: 1 }
        );
        assert!(low.status().contains(Status::INEXACT));
        let mut high = Context::new(20).unwrap();
        let f = a.decimal_lu(&mut high).unwrap();
        let x = f.solve(&arr1(&[d(0), D::new(1, 15)]), &mut high).unwrap();
        assert_eq!(x, arr1(&[d(-1), d(1)]));
        let mut up = Context::new(3).unwrap().with_rounding(Rounding::Ceiling);
        let f = arr2(&[[D::new(1234, 3)]]).decimal_lu(&mut up).unwrap();
        assert_eq!(f.packed()[(0, 0)], D::new(124, 2));
    }

    #[test]
    fn zero_pivots_shapes_and_nonfinite_values() {
        let mut cx = Context::DEFAULT;
        let empty = Array2::from_elem((0, 0), D::ZERO)
            .decimal_lu(&mut cx)
            .unwrap();
        assert!(empty.permutation().is_empty());
        assert!(
            empty
                .solve(&Array1::from_vec(vec![]), &mut cx)
                .unwrap()
                .is_empty()
        );
        let rectangle = Array2::from_elem((2, 1), D::NAN);
        assert_eq!(
            rectangle.decimal_lu(&mut cx).unwrap_err(),
            Error::Shape(SolveError::NonSquare {
                rows: 2,
                columns: 1
            })
        );
        for (a, column) in [([[0, 1], [0, 1]], 0), ([[1, 2], [2, 4]], 1)] {
            assert_eq!(
                arr2(&a).mapv(d).decimal_lu(&mut cx).unwrap_err(),
                Error::ZeroPivot { column }
            );
        }
        let bad = arr2(&[[D::new(123, 2), d(0)], [D::INFINITY, d(1)]]);
        assert_eq!(bad.decimal_lu(&mut cx).unwrap_err(), Error::NonFinite);
        let f = arr2(&[[d(1)]]).decimal_lu(&mut cx).unwrap();
        assert!(matches!(
            f.solve(&arr1(&[D::NAN, D::ZERO]), &mut cx),
            Err(Error::Shape(SolveError::Length { .. }))
        ));
        assert_eq!(f.solve(&arr1(&[D::NAN]), &mut cx), Err(Error::NonFinite));
        assert!(cx.status().is_empty());
    }

    #[test]
    fn past_old_limits_and_finite_directed_overflow() {
        let mut cx = Context::DEFAULT;
        let big = Array2::from_shape_fn((129, 129), |(i, j)| if i == j { d(2) } else { D::ZERO });
        let f_big = big.decimal_lu(&mut cx).unwrap();
        let x_big = f_big.solve(&Array1::from_elem(129, d(4)), &mut cx).unwrap();
        assert!(x_big.iter().all(|v| *v == d(2)));
        for value in [D::new(1, 1025), D::new(1, -1025)] {
            let f = arr2(&[[value.clone()]]).decimal_lu(&mut cx).unwrap();
            let x = f.solve(&arr1(&[value]), &mut cx).unwrap();
            assert_eq!(x[0], D::ONE);
        }
        let mut huge = Context::new(1025).unwrap();
        let a = arr2(&[[D::from(3)]]);
        let f = a.decimal_lu(&mut huge).unwrap();
        let x = f.solve(&arr1(&[D::ONE]), &mut huge).unwrap();
        assert_eq!(x[0].precision(), 1025);
        assert!(cx.status().is_empty());
        for (e, flag) in [(-10, Status::OVERFLOW), (10, Status::UNDERFLOW)] {
            let mut narrow = Context::new(2)
                .unwrap()
                .with_exponents(-1, 1)
                .unwrap()
                .with_rounding(Rounding::Down);
            let x = D::new(1, e);
            let err = arr2(&[[x.clone()]]).decimal_lu(&mut narrow).unwrap_err();
            assert!(matches!(err,Error::Arithmetic(status) if status.contains(flag)));
            assert!(
                matches!(f.solve(&arr1(&[x]), &mut narrow),Err(Error::Arithmetic(status)) if status.contains(flag))
            );
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix3, Vector3};

    use super::{A, B, Context, D, DecimalLu, Error, SolveError, check_swaps, d};

    #[test]
    fn static_and_dynamic_views() {
        let mut cx = Context::new(24).unwrap();
        let a = Matrix3::from_fn(|i, j| d(A[i][j]));
        let f = a.view((0, 0), (3, 3)).decimal_lu(&mut cx).unwrap();
        let rhs = Vector3::from_fn(|i, _| d(B[i]));
        check_swaps(&f, &f.solve(&rhs, &mut cx).unwrap());
        let empty = DMatrix::from_element(0, 0, D::ZERO)
            .decimal_lu(&mut cx)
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
        let rect = DMatrix::from_element(3, 1, D::NAN);
        assert!(matches!(
            rect.decimal_lu(&mut cx),
            Err(Error::Shape(SolveError::NonSquare { .. }))
        ));
    }
}
