//! Exact interval dot products and independently enumerated matrix entry extrema.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{Context, ConversionError, Decimal as D, Interval, Rounding, Status};
use numkit_arrays::IntervalDot;

type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: i128) -> I {
    I::singleton(D::from(x)).unwrap()
}

#[test]
fn exact_wide_cancellation_and_final_rounding() -> Test {
    let mut dot = IntervalDot::default();
    let x = I::singleton(D::new(1, -4096))?;
    let y = I::new(D::new(-1234, 3), D::new(1236, 3))?;
    let mut cx = Context::new(3)?
        .with_exponents(-3, 3)?
        .with_rounding(Rounding::Up);
    assert_eq!(dot.finish_round(&mut cx)?, point(0));
    dot.add_product(&x, &x)?;
    assert_eq!(dot.finish_round(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    dot.add_product(&point(1), &y)?;
    dot.add_product(&x, &x.clone().try_neg()?)?;
    assert_eq!(
        dot.finish_round(&mut cx)?,
        I::new(D::new(-124, 2), D::new(124, 2))?
    );
    assert_eq!(cx.rounding, Rounding::Up);
    assert!(cx.status().contains(Status::INEXACT));
    let mut exact = Context::UNLIMITED;
    assert_eq!(dot.finish_round(&mut exact)?, y);
    assert!(!exact.status().contains(Status::INEXACT));
    Ok(())
}

#[test]
fn directed_underflow_and_transactional_limits() -> Test {
    let mut dot = IntervalDot::default();
    let small = I::singleton(D::new(1, 4096))?;
    let signed = I::new(-D::ONE, D::ONE)?;
    dot.add_product(&small, &signed)?;
    dot.add_product(&I::singleton(D::new(0, i32::MAX))?, &signed)?;
    for wide in [D::new(1, 4097), D::new(1, -4097), "9".repeat(4097).parse()?] {
        let wide_i = I::singleton(wide)?;
        for (x, y) in [(&wide_i, &signed), (&signed, &wide_i)] {
            let mut trial = dot.clone();
            trial.add_product(x, y)?;
        }
    }
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?;
    cx.traps = Status::UNDERFLOW;
    cx.raise(Status::INEXACT);
    assert_eq!(
        dot.finish_round(&mut cx)?,
        I::new(D::new(-1, 3), D::new(1, 3))?
    );
    assert_eq!(cx.check(), Err(Status::UNDERFLOW));
    let mut sparse = IntervalDot::default();
    let huge = I::singleton(D::from_parts(false, 1u8.into(), 1_000_000_000_000)?)?;
    let tiny = I::singleton(D::from_parts(false, 1u8.into(), -1_000_000_000_000)?)?;
    sparse.add_product(&huge, &I::singleton(D::ONE)?)?;
    sparse.add_product(&I::singleton(D::ZERO)?, &I::singleton(D::ONE)?)?;
    let mut wide_cx = Context::new(8)?;
    assert_eq!(sparse.finish_round(&mut wide_cx)?, huge);
    let mut sparse_neg = IntervalDot::default();
    sparse_neg.add_product(&tiny, &I::singleton(D::ONE)?)?;
    sparse_neg.add_product(&I::singleton(D::ZERO)?, &I::singleton(D::ONE)?)?;
    assert_eq!(sparse_neg.finish_round(&mut wide_cx)?, tiny);
    Ok(())
}

#[cfg(any(feature = "ndarray", feature = "nalgebra"))]
mod matrices {
    use core::ops::Index;

    use super::{Context, D, I, Rounding};

    // Integer hundredths, including negative, mixed and positive intervals.
    pub fn left(i: usize, k: usize) -> [i128; 2] {
        let x = 81 * i as i128 - 23 * k as i128 - 16;
        [x, x + 35]
    }

    pub fn right(k: usize, j: usize) -> [i128; 2] {
        let x = 101 * k as i128 - 53 * j as i128 - 91;
        [x, x + 54]
    }

    pub fn input([lo, hi]: [i128; 2]) -> I {
        I::new(D::new(lo, 2), D::new(hi, 2)).unwrap()
    }

    // For each entry independently vary the six input endpoints. The
    // product has four decimal places, so all extrema fit exact integers.
    pub fn check(output: &impl Index<(usize, usize), Output = I>, precision: usize) {
        let round = |x, mode| {
            Context::new(precision)
                .unwrap()
                .with_rounding(mode)
                .round(&D::new(x, 4))
        };
        for i in 0..2 {
            for j in 0..4 {
                let mut lo = i128::MAX;
                let mut hi = i128::MIN;
                for mask in 0usize..64 {
                    let dot = (0..3)
                        .map(|k| {
                            left(i, k)[(mask >> (2 * k)) & 1]
                                * right(k, j)[(mask >> (2 * k + 1)) & 1]
                        })
                        .sum::<i128>();
                    lo = lo.min(dot);
                    hi = hi.max(dot);
                }
                assert_eq!(
                    output[(i, j)],
                    I::new(round(lo, Rounding::Floor), round(hi, Rounding::Ceiling)).unwrap()
                );
            }
        }
    }
}

#[cfg(feature = "ndarray")]
mod nd {
    use ndarray::{Array2, arr2, s};
    use numkit_arrays::{CheckedArray, Error, VerifiedMatMul};

    use super::{Context, D, I, Test, matrices, point};

    #[test]
    fn reversed_rows_stepped_columns_and_transpose() -> Test {
        let a = Array2::from_shape_fn((2, 6), |(i, k)| {
            matrices::input(matrices::left(1 - i, k / 2))
        });
        let b = Array2::from_shape_fn((4, 3), |(j, k)| matrices::input(matrices::right(k, j)));
        let a = a.slice(s![..;-1, ..;2]);
        for p in [1, 4, 40] {
            let mut cx = Context::new(p)?;
            let out = a.verified_matmul(&b.t(), &mut cx)?;
            assert_eq!(out.dim(), (2, 4));
            matrices::check(&out, p);
            assert_eq!(
                a.row(1).exact_dot(&b.row(2))?.finish_round(&mut cx)?,
                out[(1, 2)]
            );
        }
        Ok(())
    }

    #[test]
    fn shape_capacity_and_row_major_errors() -> Test {
        let mut cx = Context::new(4)?;
        let a = arr2(&[[point(1)], [I::singleton(D::new(1, 5000))?]]);
        let b = Array2::from_elem((1, 3), point(1));
        assert!(matches!(
            a.verified_matmul(&a, &mut cx),
            Err(Error::Shape { .. })
        ));
        let wide = a.verified_matmul(&b, &mut cx)?;
        assert_eq!(wide[(0, 0)], point(1));
        assert_eq!(wide[(1, 0)], I::singleton(D::new(1, 5000))?);
        assert_eq!(wide[(1, 2)], I::singleton(D::new(1, 5000))?);
        let a = Array2::from_elem((isize::MAX as usize, 0), point(0));
        let b = Array2::from_elem((0, 3), point(0));
        assert!(matches!(
            a.verified_matmul(&b, &mut cx),
            Err(Error::Shape { .. })
        ));
        let a = Array2::from_elem((2, 0), point(0));
        assert_eq!(
            a.verified_matmul(&b, &mut cx)?,
            Array2::from_elem((2, 3), point(0))
        );
        assert_eq!(b.verified_matmul(&b.t(), &mut cx)?.dim(), (0, 0));
        Ok(())
    }
}

#[cfg(feature = "nalgebra")]
mod na {
    use nalgebra::{DMatrix, Matrix1, Matrix3x4};
    use numkit_arrays::{Error, VerifiedMatMul};

    use super::{Context, ConversionError, D, I, Status, Test, matrices, point};

    #[test]
    fn stepped_times_static_and_aliases() -> Test {
        let a = DMatrix::from_fn(3, 6, |i, k| matrices::input(matrices::left(i / 2, k / 2)));
        let a = a.view_with_steps((0, 1), (2, 3), (1, 1));
        let b = Matrix3x4::from_fn(|k, j| matrices::input(matrices::right(k, j)));
        for p in [1, 4, 40] {
            let mut cx = Context::new(p)?;
            let out = a.verified_matmul(&b, &mut cx)?;
            assert_eq!(out.shape(), (2, 4));
            matrices::check(&out, p);
            let signed = Matrix1::new(I::new(-D::ONE, D::ONE)?);
            assert_eq!(signed.verified_matmul(&signed, &mut cx)?, signed);
        }
        Ok(())
    }

    #[test]
    fn column_major_overflow_and_empty_shapes() -> Test {
        let mut cx = Context::new(2)?.with_exponents(-1, 1)?;
        let a = DMatrix::from_element(3, 1, point(1));
        let b = DMatrix::from_row_slice(1, 2, &[I::singleton(D::new(111, 2))?, point(1000)]);
        assert_eq!(
            a.verified_matmul(&b, &mut cx),
            Err(Error::Element {
                index: 3,
                source: ConversionError::Range
            })
        );
        assert!(cx.status().contains(Status::INEXACT | Status::OVERFLOW));
        assert!(matches!(
            a.verified_matmul(&a, &mut cx),
            Err(Error::Shape { .. })
        ));
        let a = DMatrix::from_element(2, 0, point(1));
        assert_eq!(
            a.verified_matmul(&a.transpose(), &mut cx)?,
            DMatrix::from_element(2, 2, point(0))
        );
        Ok(())
    }
}
