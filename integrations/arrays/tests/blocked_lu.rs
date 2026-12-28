//! Compare panel and row-wise elimination, including the failure order.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use core::ops::Index;

use numkit::{Context, Decimal as D, Rounding, Status};
use numkit_arrays::{DecimalBlockedLu, Lu};

type Test = Result<(), Box<dyn std::error::Error>>;

fn compare(
    expected: &Lu<impl Index<(usize, usize), Output = D>>,
    actual: &Lu<impl Index<(usize, usize), Output = D>>,
) {
    assert_eq!(expected.permutation(), actual.permutation());
    let n = expected.permutation().len();
    for i in 0..n {
        for j in 0..n {
            let a = &expected.packed()[(i, j)];
            let b = &actual.packed()[(i, j)];
            assert!(a.total_cmp(b).is_eq(), "factor ({i},{j}): {a} vs {b}");
        }
    }
}

fn entry(n: usize, i: usize, j: usize) -> D {
    // Reverse the rows of a strictly diagonally dominant matrix so
    // early pivots include rows from outside the current panel.
    let row = n - 1 - i;
    if row == j {
        return D::from(1000);
    }
    if (i + j).is_multiple_of(9) {
        return -D::ZERO;
    }
    D::from(((row * 47 + j * 29 + 3) % 19) as i32 - 9)
}

fn compare_methods<M: DecimalBlockedLu + Sync>(a: &M) -> Test
where
    M::Output: Send + Index<(usize, usize), Output = D>,
{
    for mode in [Rounding::HalfEven, Rounding::Floor, Rounding::Ceiling] {
        let mut cx = Context::new(9)?
            .with_rounding(mode)
            .with_traps(Status::INEXACT);
        cx.raise(Status::OVERFLOW);
        let mut reference = cx;
        let baseline = a.decimal_lu(&mut reference)?;
        for width in [1, 3, 8, 128] {
            let mut serial = cx;
            let factor = a.decimal_lu_blocked(width, &mut serial)?;
            compare(&baseline, &factor);
            assert_eq!(serial.status(), reference.status());
            assert_eq!(serial.check(), reference.check());
            #[cfg(feature = "rayon")]
            for workers in [1, 3] {
                let pool = rayon::ThreadPoolBuilder::new()
                    .num_threads(workers)
                    .build()?;
                let mut parallel = cx;
                let factor = pool.install(|| a.par_decimal_lu_blocked(width, &mut parallel))?;
                compare(&baseline, &factor);
                assert_eq!(parallel.status(), reference.status());
                assert_eq!(parallel.check(), reference.check());
            }
        }
    }
    Ok(())
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array1, Array2, arr2, s};
    use numkit_arrays::{DecimalLu, LuError as Error, SolveError};

    use super::{Context, D, DecimalBlockedLu, Rounding, Status, Test, compare_methods, entry};

    #[test]
    fn strided_panels_and_last_partial_tile() -> Test {
        for n in [0, 1, 7, 17] {
            let a = Array2::from_shape_fn((2 * n, 2 * n), |(i, j)| entry(n, i / 2, j / 2));
            compare_methods(&a.slice(s![..;2,..;2]))?;
        }
        Ok(())
    }

    #[test]
    fn enlarged_exact_bidiagonal_factors() -> Test {
        // L has subdiagonal 1/2. U has diagonal 2 and superdiagonal 1.
        // Reverse the rows of LU. Every expected pivot and packed entry
        // follows directly, with the all-ones vector solving A x = row sums.
        for n in [128, 129, 257, 512] {
            let a = Array2::from_shape_fn((n, n), |(i, j)| {
                let k = n - 1 - i;
                if j == k {
                    if j == 0 { D::from(2) } else { D::new(25, 1) }
                } else if j.abs_diff(k) == 1 {
                    D::ONE
                } else {
                    D::ZERO
                }
            });
            let b = Array1::from_shape_fn(n, |i| {
                if i == 0 {
                    D::new(35, 1)
                } else if i == n - 1 {
                    D::from(3)
                } else {
                    D::new(45, 1)
                }
            });
            let mut cx = Context::new(64)?;
            let f = a.decimal_lu_blocked(29, &mut cx)?;
            assert_eq!(f.permutation(), (0..n).rev().collect::<Vec<_>>());
            for ((i, j), x) in f.packed().indexed_iter() {
                let expected = if j == i {
                    D::from(2)
                } else if j == i + 1 {
                    D::ONE
                } else if i == j + 1 {
                    D::new(5, 1)
                } else {
                    D::ZERO
                };
                assert_eq!(x, &expected);
            }
            let flags = cx.status();
            if n == 128 {
                let mut plain = Context::new(64)?;
                super::compare(&f, &a.decimal_lu(&mut plain)?);
                assert_eq!(plain.status(), flags);
            }
            // Recurring decimal scales may drop trailing zeros even
            // though every entry of the solution is exact.
            assert_eq!(f.solve(&b, &mut cx)?, Array1::from_elem(n, D::ONE));
            assert_eq!(
                cx.status(),
                Status::ROUNDED,
                "n={n}, factor flags {flags:?}"
            );
            #[cfg(feature = "rayon")]
            {
                let mut par = Context::new(64)?;
                super::compare(&f, &a.par_decimal_lu_blocked(29, &mut par)?);
                assert_eq!(par.status(), flags);
            }
        }
        Ok(())
    }

    #[test]
    fn errors_follow_panel_then_trailing_row_order() -> Test {
        let settings = Context::new(3)?
            .with_exponents(-2, 2)?
            .with_rounding(Rounding::Down);
        // Scalar elimination visits column 2 before finding the zero pivot.
        let a = arr2(&[[1, 0, 999], [-1, 0, 999], [0, 0, 1]]).mapv(D::from);
        let mut serial = settings;
        assert!(
            matches!(a.decimal_lu(&mut serial),Err(Error::Arithmetic(s)) if s.contains(Status::OVERFLOW))
        );
        let mut blocked = settings;
        assert_eq!(
            a.decimal_lu_blocked(2, &mut blocked).unwrap_err(),
            Error::ZeroPivot { column: 1 }
        );
        assert!(blocked.status().is_empty());
        // The first failing trailing row overflows. The later row would
        // underflow at 10^−3 × 10^−3, but its flags must be discarded.
        let small = D::new(1, 3);
        let a = arr2(&[
            [D::ONE, D::from(999), small.clone()],
            [-D::ONE, D::from(999), D::ZERO],
            [small, D::ZERO, D::ZERO],
        ]);
        blocked.raise(Status::INVALID_OPERATION);
        let error = a.decimal_lu_blocked(1, &mut blocked).unwrap_err();
        assert!(
            matches!(error,Error::Arithmetic(flags) if flags.contains(Status::OVERFLOW) && !flags.intersects(Status::UNDERFLOW|Status::INVALID_OPERATION))
        );
        assert!(
            blocked
                .status()
                .contains(Status::INVALID_OPERATION | Status::OVERFLOW)
        );
        #[cfg(feature = "rayon")]
        {
            let mut par = settings;
            par.raise(Status::INVALID_OPERATION);
            assert_eq!(a.par_decimal_lu_blocked(1, &mut par).unwrap_err(), error);
            assert_eq!(par.status(), blocked.status());
        }
        Ok(())
    }

    #[test]
    fn reject_limits_before_rounding() -> Test {
        let mut cx = Context::new(65)?;
        let bad = Array2::from_elem((1, 1), D::NAN);
        for width in [0, 129, usize::MAX] {
            assert_eq!(
                bad.decimal_lu_blocked(width, &mut cx).unwrap_err(),
                Error::Limit
            );
        }
        for (n, p) in [(512, 65), (513, 1), (1, 1025)] {
            let mut limited = Context::new(p)?;
            assert_eq!(
                Array2::from_elem((n, n), D::NAN)
                    .decimal_lu_blocked(8, &mut limited)
                    .unwrap_err(),
                Error::Limit
            );
            assert!(limited.status().is_empty());
        }
        assert_eq!(
            bad.decimal_lu_blocked(128, &mut cx).unwrap_err(),
            Error::NonFinite
        );
        let wide = Array2::from_elem((1, 2), D::NAN);
        assert_eq!(
            wide.decimal_lu_blocked(1, &mut cx).unwrap_err(),
            Error::Shape(SolveError::NonSquare {
                rows: 1,
                columns: 2
            })
        );
        assert!(cx.status().is_empty());
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, DVector, Matrix3};

    use super::{Context, D, DecimalBlockedLu, Test, compare_methods, entry};

    #[test]
    fn static_and_strided_factors_and_solves() -> Test {
        let a = Matrix3::from_fn(|i, j| entry(3, i, j));
        compare_methods(&a)?;
        let b = DMatrix::from_fn(31, 31, |i, j| entry(16, i / 2, j / 2));
        let view = b.view_with_steps((0, 0), (16, 16), (1, 1));
        compare_methods(&view)?;
        let mut cx = Context::new(24)?;
        let rhs = view.column(0).into_owned();
        let f = view.decimal_lu_blocked(3, &mut cx)?;
        let result = f.solve(&rhs, &mut cx)?;
        let expected = DVector::from_fn(16, |i, _| if i == 0 { D::ONE } else { D::ZERO });
        for (x, target) in result.iter().zip(expected.iter()) {
            assert!((x - target).abs() < D::new(1, 20));
        }
        Ok(())
    }
}
