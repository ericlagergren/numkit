//! Exact checks of the returned eigenpairs and both residual diagnostics.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Context, Decimal as D, Rational as Q};
use numkit_arrays::{DecimalSymmetricEigen, EigenError as Error, Eigenpairs};

fn d(n: i128) -> D {
    D::new(n, 0)
}

fn magnitude(x: Q) -> Q {
    if x < Q::ZERO { -x } else { x }
}

fn verify(
    a: &impl Index<(usize, usize), Output = D>,
    result: &Eigenpairs<impl Index<(usize, usize), Output = D>>,
) {
    let n = result.values.len();
    let v = |i, j| result.vectors[(i, j)].to_rational().unwrap();
    let mut residual = Q::ZERO;
    let mut orthogonality = Q::ZERO;
    for i in 0..n {
        for (j, eigenvalue) in result.values.iter().enumerate() {
            let mut r = -v(i, j) * eigenvalue.to_rational().unwrap();
            let mut o = if i == j { -Q::ONE } else { Q::ZERO };
            for k in 0..n {
                r += a[(i, k)].to_rational().unwrap() * v(k, j);
                o += v(k, i) * v(k, j);
            }
            residual = residual.max(magnitude(r));
            orthogonality = orthogonality.max(magnitude(o));
        }
    }
    assert_eq!(result.max_residual.to_rational().unwrap(), residual);
    assert_eq!(
        result.max_orthogonality_error.to_rational().unwrap(),
        orthogonality
    );
    assert!(result.values.windows(2).all(|x| x[0] <= x[1]));
    assert!(result.rotations <= result.sweeps * n * n.saturating_sub(1) / 2);
}

// Eigenvalues of the second-difference matrix are 2 - √2, 2, 2 + √2.
const SECOND: [[i128; 3]; 3] = [[2, -1, 0], [-1, 2, -1], [0, -1, 2]];

#[cfg(feature = "ndarray")]
#[allow(unsafe_code, reason = "a global allocator needs it")]
mod storage {
    use std::{
        alloc::{GlobalAlloc, Layout, System},
        cell::Cell,
    };

    use ndarray::Array2;

    use super::{Context, D, DecimalSymmetricEigen, Error};

    const SQUARE_BYTES: usize = 9 * size_of::<D>();

    thread_local! {
        static SQUARE_REQUESTS_LEFT: Cell<usize> = const { Cell::new(0) };
    }

    struct RefuseSquare;

    #[global_allocator]
    static ALLOCATOR: RefuseSquare = RefuseSquare;

    // SAFETY: Non-refused allocations and all deallocations are forwarded to System.
    unsafe impl GlobalAlloc for RefuseSquare {
        unsafe fn alloc(&self, layout: Layout) -> *mut u8 {
            if layout.size() == SQUARE_BYTES {
                let left = SQUARE_REQUESTS_LEFT.get();
                SQUARE_REQUESTS_LEFT.set(left.saturating_sub(1));
                if left == 1 {
                    return std::ptr::null_mut();
                }
            }
            // SAFETY: The caller upholds System's allocation contract.
            unsafe { System.alloc(layout) }
        }

        unsafe fn dealloc(&self, ptr: *mut u8, layout: Layout) {
            // SAFETY: The caller upholds System's deallocation contract.
            unsafe { System.dealloc(ptr, layout) }
        }
    }

    #[test]
    fn reports_refused_dense_workspace() {
        let a = Array2::from_shape_fn((3, 3), |(i, j)| if i == j { D::ONE } else { D::ZERO });
        let mut cx = Context::new(24).unwrap();
        // Refuse the input, rotation basis, working copy and sorted output in turn.
        for request in 1..=4 {
            SQUARE_REQUESTS_LEFT.set(request);
            let result = a.decimal_symmetric_eigen(&D::ZERO, 0, &mut cx);
            let remaining = SQUARE_REQUESTS_LEFT.replace(0);
            assert_eq!(remaining, 0);
            assert_eq!(result.unwrap_err(), Error::Limit);
            assert!(cx.status().is_empty());
        }
    }
}

fn algebraic(result: &Eigenpairs<impl Index<(usize, usize), Output = D>>) {
    assert_eq!(result.values.len(), 3);
    assert!(result.values[0] < d(1) && result.values[2] > d(3));
    let tol = Q::new(1, 10_u128.pow(25)).unwrap();
    for (i, x) in result.values.iter().enumerate() {
        let y = x.to_rational().unwrap() - Q::from_integer(2);
        let e = if i == 1 {
            y
        } else {
            &y * &y - Q::from_integer(2)
        };
        assert!(magnitude(e) < tol);
    }
    assert!(result.max_residual < D::new(1, 25));
    assert!(result.max_orthogonality_error < D::new(1, 25));
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit::{Rounding, Status};
    use numkit_arrays::SolveError;

    use super::{
        Context, D, DecimalSymmetricEigen, Error, Q, SECOND, algebraic, d, magnitude, verify,
    };

    #[test]
    fn strided_second_difference_with_sticky_flags() {
        let mut a = Array2::from_elem((6, 6), D::NAN);
        a.slice_mut(s![..;2,..;2]).assign(&arr2(&SECOND).mapv(d));
        let view = a.slice(s![..;2,..;2]);
        let mut cx = Context::new(32).unwrap().with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let result = view
            .decimal_symmetric_eigen(&D::new(1, 32), 16, &mut cx)
            .unwrap();
        algebraic(&result);
        verify(&view, &result);
        assert_eq!(result.vectors.dim(), (3, 3));
        assert!(result.max_off_diagonal <= D::new(1, 32));
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert!(cx.status().contains(Status::OVERFLOW | Status::INEXACT));
        assert_eq!(view, arr2(&SECOND).mapv(d));
    }

    #[test]
    fn exact_integer_spectra_including_repeated_and_singular_cases() {
        let mut cx = Context::new(32).unwrap();
        for n in 2..=8 {
            for shift in [1, 2, 3] {
                // H = h I - 2 u uᵀ, h = uᵀu. Since H² = h² I,
                // H diag(b) H has eigenvalues h² b including multiplicities.
                let u = |i: usize| i as i128 + shift;
                let h: i128 = (0..n).map(|i| u(i) * u(i)).sum();
                let entry = |i, j| {
                    if i == j {
                        h - 2 * u(i) * u(j)
                    } else {
                        -2 * u(i) * u(j)
                    }
                };
                let b = |i: usize| ((i as i128 + shift) % 5) - 2;
                let a = Array2::from_shape_fn((n, n), |(i, j)| {
                    d((0..n).map(|k| entry(i, k) * b(k) * entry(k, j)).sum())
                });
                let mut expected: Vec<_> = (0..n).map(|i| h * h * b(i)).collect();
                expected.sort();
                let result = a
                    .decimal_symmetric_eigen(&D::new(1, 30), 32, &mut cx)
                    .unwrap();
                assert_eq!(result.values.len(), n);
                for (x, expected) in result.values.iter().zip(expected) {
                    let diff = x.to_rational().unwrap() - Q::from_integer(expected);
                    assert!(magnitude(diff) < Q::new(1, 10_u128.pow(22)).unwrap());
                }
                assert!(result.max_residual < D::new(1, 22));
                assert!(result.max_orthogonality_error < D::new(1, 28));
                assert!(result.max_off_diagonal <= D::new(1, 30));
                verify(&a, &result);
            }
        }
    }

    #[test]
    fn tightly_clustered_values_and_final_precision() {
        let delta = D::new(1, 30);
        let a = arr2(&[[D::ONE, delta.clone()], [delta.clone(), D::ONE]]);
        let mut high = Context::new(40).unwrap();
        let result = a.decimal_symmetric_eigen(&D::ZERO, 1, &mut high).unwrap();
        assert_eq!(result.values, [&D::ONE - &delta, &D::ONE + &delta]);
        assert_eq!((result.sweeps, result.rotations), (1, 1));
        verify(&a, &result);
        let mut low = Context::new(10).unwrap();
        let result = a.decimal_symmetric_eigen(&D::ZERO, 1, &mut low).unwrap();
        assert_eq!(result.values, [D::ONE, D::ONE]);
        assert_eq!(result.max_off_diagonal, D::ZERO);
        assert!(result.max_residual > D::ZERO);
        verify(&a, &result);
    }

    #[test]
    fn budget_and_absolute_threshold() {
        let mut cx = Context::new(24).unwrap();
        let a = arr2(&SECOND).mapv(d);
        assert_eq!(
            a.decimal_symmetric_eigen(&D::ZERO, 0, &mut cx).unwrap_err(),
            Error::NoConvergence {
                sweeps: 0,
                max_off_diagonal: D::ONE,
            }
        );
        let done = a.decimal_symmetric_eigen(&D::ONE, 0, &mut cx).unwrap();
        assert_eq!((done.sweeps, done.rotations), (0, 0));
        assert_eq!(done.max_residual, D::ONE);
        verify(&a, &done);
        let err = a.decimal_symmetric_eigen(&D::ZERO, 1, &mut cx).unwrap_err();
        assert!(
            matches!(err,Error::NoConvergence{sweeps:1,max_off_diagonal} if max_off_diagonal>D::ZERO)
        );
        assert!(cx.status().contains(Status::INEXACT));
    }

    #[test]
    fn diagonal_sort_empty_and_directed_rounding() {
        let mut cx = Context::new(3).unwrap().with_rounding(Rounding::Ceiling);
        let empty = Array2::from_elem((0, 0), D::ZERO)
            .decimal_symmetric_eigen(&D::ZERO, 0, &mut cx)
            .unwrap();
        assert!(empty.values.is_empty());
        assert_eq!(empty.vectors.dim(), (0, 0));
        assert_eq!(empty.max_residual, D::ZERO);
        let a = arr2(&[
            [d(3), d(0), d(0)],
            [d(0), D::new(1234, 3), d(0)],
            [d(0), d(0), d(-2)],
        ]);
        let done = a.decimal_symmetric_eigen(&D::ZERO, 0, &mut cx).unwrap();
        assert_eq!(done.values, [d(-2), D::new(124, 2), d(3)]);
        assert_eq!(done.max_residual, D::new(6, 3));
        assert_eq!(done.max_orthogonality_error, D::ZERO);
        verify(&a, &done);
    }

    #[test]
    fn invalid_inputs_and_bounds() {
        let mut cx = Context::DEFAULT;
        let a = Array2::from_elem((2, 3), D::NAN);
        assert_eq!(
            a.decimal_symmetric_eigen(&D::ZERO, 1, &mut cx).unwrap_err(),
            Error::Shape(SolveError::NonSquare {
                rows: 2,
                columns: 3
            })
        );
        let a = arr2(&[[d(1)]]);
        for tolerance in [d(-1), D::NAN, D::INFINITY] {
            assert_eq!(
                a.decimal_symmetric_eigen(&tolerance, 1, &mut cx)
                    .unwrap_err(),
                Error::InvalidTolerance
            );
        }
        for x in [D::NAN, D::INFINITY] {
            assert_eq!(
                arr2(&[[x]])
                    .decimal_symmetric_eigen(&D::ZERO, 1, &mut cx)
                    .unwrap_err(),
                Error::NonFinite
            );
        }
        let asym = arr2(&[[d(1), d(2)], [D::new(20000000000000001, 16), d(1)]]);
        assert_eq!(
            asym.decimal_symmetric_eigen(&D::ZERO, 1, &mut cx)
                .unwrap_err(),
            Error::NotSymmetric { row: 1, column: 0 }
        );
        let diag17 = Array2::from_shape_fn((17, 17), |(i, j)| if i == j { d(2) } else { D::ZERO });
        let r17 = diag17
            .decimal_symmetric_eigen(&D::ZERO, 1, &mut cx)
            .unwrap();
        assert_eq!(r17.values.len(), 17);
        assert!(r17.values.iter().all(|v| *v == d(2)));
        for value in [
            D::new(1, 513),
            D::new(1, -513),
            "7".repeat(513).parse().unwrap(),
        ] {
            let r = arr2(&[[value.clone()]])
                .decimal_symmetric_eigen(&D::ZERO, 1, &mut cx)
                .unwrap();
            assert_eq!(r.values, [cx.round(&value)]);
        }
        let r65 = a.decimal_symmetric_eigen(&D::ZERO, 65, &mut cx).unwrap();
        assert_eq!(r65.values.len(), 1);
        let mut huge = Context::new(513).unwrap();
        let r513 = arr2(&[[d(3)]])
            .decimal_symmetric_eigen(&D::ZERO, 1, &mut huge)
            .unwrap();
        assert_eq!(r513.values, [d(3)]);
        assert!(cx.status().contains(Status::INEXACT));
    }

    #[test]
    fn narrow_context_and_extreme_norms() {
        let mut cx = Context::new(24).unwrap().with_exponents(-300, 300).unwrap();
        for scale in [300, -300] {
            let a = arr2(&[[2, -1], [-1, 2]]).mapv(|n| D::new(n, scale));
            let result = a.decimal_symmetric_eigen(&D::ZERO, 1, &mut cx).unwrap();
            assert_eq!(result.values, [D::new(1, scale), D::new(3, scale)]);
            verify(&a, &result);
        }
        for (scale, flag) in [(10, Status::UNDERFLOW), (-10, Status::OVERFLOW)] {
            let mut tiny = Context::new(2)
                .unwrap()
                .with_exponents(-1, 1)
                .unwrap()
                .with_rounding(Rounding::Down);
            let a = arr2(&[[D::new(1, scale)]]);
            let error = a
                .decimal_symmetric_eigen(&D::ZERO, 0, &mut tiny)
                .unwrap_err();
            assert!(matches!(error,Error::Arithmetic(status) if status.contains(flag)));
            assert!(tiny.status().contains(flag));
        }
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix3};

    use super::{Context, D, DecimalSymmetricEigen, Error, SECOND, algebraic, d, verify};

    #[test]
    fn static_views_and_dynamic_shapes() {
        let mut cx = Context::new(32).unwrap();
        let a = Matrix3::from_fn(|i, j| d(SECOND[i][j]));
        let view = a.view((0, 0), (3, 3));
        let result = view
            .decimal_symmetric_eigen(&D::new(1, 32), 16, &mut cx)
            .unwrap();
        algebraic(&result);
        verify(&a, &result);
        let empty = DMatrix::from_element(0, 0, D::ZERO)
            .decimal_symmetric_eigen(&D::ZERO, 0, &mut cx)
            .unwrap();
        assert_eq!(empty.vectors.shape(), (0, 0));
        let rect = DMatrix::from_element(3, 2, D::NAN);
        assert!(matches!(
            rect.decimal_symmetric_eigen(&D::ZERO, 0, &mut cx),
            Err(Error::Shape(_))
        ));
    }
}
