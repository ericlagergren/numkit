//! Exact checks for the Schur pivots and signed squares of Cholesky factors.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::{Decimal as D, Interval, MAX_EXPONENT, Rational as Q};
use numkit_arrays::{
    CholeskyError as Error, CholeskyVerification as Outcome, SolveError, VerifiedCholesky,
};

type Entry = Interval<D>;
type Pivot = (Q, Q);
type Test = Result<(), Box<dyn std::error::Error>>;

fn run(m: usize, n: usize, data: &[Entry], precision: usize) -> Result<Outcome<Vec<Entry>>, Error> {
    macro_rules! verify {
        ($matrix:expr) => {{
            $matrix
                .verified_cholesky(precision)
                .map(|outcome| match outcome {
                    Outcome::Certified { lower, pivots } => {
                        let mut entries = Vec::new();
                        for i in 0..m {
                            for j in 0..n {
                                entries.push(lower[(i, j)].clone());
                            }
                        }
                        Outcome::Certified {
                            lower: entries,
                            pivots,
                        }
                    }
                    Outcome::NonPositive { column, pivot } => {
                        Outcome::NonPositive { column, pivot }
                    }
                    Outcome::Unresolved { column, pivot } => Outcome::Unresolved { column, pivot },
                })
        }};
    }
    #[cfg(feature = "ndarray")]
    let nd = verify!(ndarray::ArrayView2::from_shape((m, n), data).unwrap());
    #[cfg(feature = "nalgebra")]
    let na = verify!(nalgebra::DMatrix::from_row_slice(m, n, data));
    #[cfg(all(feature = "ndarray", feature = "nalgebra"))]
    assert_eq!(nd, na);
    #[cfg(feature = "ndarray")]
    {
        nd
    }
    #[cfg(not(feature = "ndarray"))]
    {
        na
    }
}

fn pair(x: i128, y: i128) -> Entry {
    Entry::new(D::from(x), D::from(y)).unwrap()
}

fn point(x: i128) -> Entry {
    pair(x, x)
}

fn certificate(result: Outcome<Vec<Entry>>) -> (Vec<Entry>, Vec<Pivot>) {
    let Outcome::Certified { lower, pivots } = result else {
        panic!("expected certificate, got {result:?}");
    };
    for (lo, hi) in &pivots {
        assert!(lo > &Q::ZERO && lo <= hi);
    }
    (lower, pivots)
}

fn signed_square(x: &D) -> Q {
    let q = x.to_rational().unwrap();
    if q < Q::ZERO { -(&q * &q) } else { &q * &q }
}

#[test]
fn exact_three_row_factors_through_crossing_intervals() -> Test {
    let axes = [
        (19, 20, 21),
        (-5, -2, 1),
        (-1, 1, 3),
        (12, 14, 16),
        (-5, -4, -3),
        (10, 12, 14),
    ];
    let a = [0, 1, 2, 1, 3, 4, 2, 4, 5].map(|i| pair(axes[i].0, axes[i].2));
    let mut first = None;
    for precision in [1, 9, 30] {
        let (lower, pivots) = certificate(run(3, 3, &a, precision)?);
        assert_eq!(&pivots, first.get_or_insert_with(|| pivots.clone()));
        // The first off-diagonal crosses zero. Its square has lower
        // bound zero, so the next pivot cannot exceed 16.
        assert_eq!(pivots[1], (Q::new(203, 19)?, Q::new(16, 1)?));
        for i in [1, 2, 5] {
            assert_eq!(lower[i], point(0));
        }
        let factors: Vec<_> = [0, 3, 4, 6, 7, 8]
            .iter()
            .map(|&i| {
                let (lo, hi) = lower[i].as_bounds();
                (signed_square(lo), signed_square(hi))
            })
            .collect();
        for mut code in 0..729 {
            let [a, b, c, d, e, f] = axes.map(|(lo, mid, hi)| {
                let j = code % 3;
                code /= 3;
                [lo, mid, hi][j]
            });
            let minor = a * d - b * b;
            let cross = a * e - b * c;
            let det = a * d * f + 2 * b * c * e - a * e * e - d * c * c - f * b * b;
            assert!(a > 0 && minor > 0 && det > 0);
            // Determinant ratios and signed squares of each factor
            // avoid evaluating any reference square root.
            let expected = [
                Q::new(a, 1)?,
                Q::new(b * b.abs(), a.unsigned_abs())?,
                Q::new(minor, a.unsigned_abs())?,
                Q::new(c * c.abs(), a.unsigned_abs())?,
                Q::new(cross * cross.abs(), (a * minor).unsigned_abs())?,
                Q::new(det, minor.unsigned_abs())?,
            ];
            for ((lo, hi), j) in pivots.iter().zip([0, 2, 5]) {
                assert!(lo <= &expected[j] && &expected[j] <= hi);
            }
            for ((lo, hi), value) in factors.iter().zip(&expected) {
                assert!(lo <= value && value <= hi);
            }
        }
    }
    Ok(())
}

#[test]
fn signed_rounding_and_nearly_singular_points() -> Test {
    let a = [2, -1, -1, 3].map(point);
    let (lower, pivots) = certificate(run(2, 2, &a, 1)?);
    assert_eq!(lower[0], pair(1, 2));
    assert_eq!(lower[2], Entry::new(D::new(-8, 1), D::new(-7, 1))?);
    assert_eq!(pivots[1], (Q::new(5, 2)?, Q::new(5, 2)?));
    let corner = Entry::singleton(format!("1.{}1", "0".repeat(499)).parse()?)?;
    let data = [point(1), point(1), point(1), corner];
    let exact = D::from_parts(false, 1u8.into(), -250)?;
    for p in [1, 1024] {
        let (lower, pivots) = certificate(run(2, 2, &data, p)?);
        assert_eq!(lower[3], Entry::singleton(exact.clone())?);
        assert_eq!(pivots[1].0, signed_square(&exact));
        assert_eq!(pivots[1].0, pivots[1].1);
    }
    Ok(())
}

#[test]
fn separate_nonpositive_and_inconclusive_pivots() -> Test {
    let fail = [pair(1, 2), pair(2, 3), pair(2, 3), pair(1, 2)];
    let both = [pair(1, 2), pair(-2, -1), pair(-2, -1), pair(4, 5)];
    // Every matrix in the next family is positive definite. With t
    // the first off-diagonal, the true final pivot is
    // 15/2 − 5(10−t)/(2(10+t)) ≥ 5. Independent bounds lose that link.
    let mut all = [10, 0, 5, 0, 10, 5, 5, 5, 10].map(point);
    all[1] = pair(0, 9);
    all[3] = all[1].clone();
    for p in [1, 40, 1024] {
        assert_eq!(
            run(2, 2, &fail, p)?,
            Outcome::NonPositive {
                column: 1,
                pivot: (Q::new(-8, 1)?, Q::ZERO)
            }
        );
        assert_eq!(
            run(2, 2, &both, p)?,
            Outcome::Unresolved {
                column: 1,
                pivot: (Q::ZERO, Q::new(9, 2)?)
            }
        );
        assert_eq!(
            run(3, 3, &all, p)?,
            Outcome::Unresolved {
                column: 2,
                pivot: (Q::new(-215, 38)?, Q::new(299, 40)?)
            }
        );
        assert_eq!(
            run(1, 1, &[point(0)], p)?,
            Outcome::NonPositive {
                column: 0,
                pivot: (Q::ZERO, Q::ZERO)
            }
        );
        assert_eq!(
            run(1, 1, &[pair(-1, 1)], p)?,
            Outcome::Unresolved {
                column: 0,
                pivot: (-Q::ONE, Q::ONE)
            }
        );
    }
    Ok(())
}

#[test]
fn explicit_work_and_shape_limits() -> Test {
    let (lower, pivots) = certificate(run(0, 0, &[], 5)?);
    assert!(lower.is_empty() && pivots.is_empty());
    assert_eq!(
        run(1, 2, &[point(1), point(0)], 5),
        Err(Error::Shape(SolveError::NonSquare {
            rows: 1,
            columns: 2
        }))
    );
    let asym = [point(0), pair(-1, 1), point(0), point(0)];
    assert_eq!(
        run(2, 2, &asym, 5),
        Err(Error::NotSymmetric { row: 1, column: 0 })
    );
    let mut diag17 = vec![point(0); 289];
    for i in 0..17 {
        diag17[18 * i] = point(4);
    }
    let (lower17, _) = certificate(run(17, 17, &diag17, 9)?);
    assert_eq!(lower17[288], point(2));
    assert_eq!(run(1, 1, &[point(1)], 0), Err(Error::Limit));
    assert_eq!(certificate(run(1, 1, &[point(1)], 1025)?).0[0], point(1));
    let value = |exp| Entry::singleton(D::from_parts(false, 1u8.into(), exp).unwrap()).unwrap();
    for e in [-1026, 1024] {
        let (l, _) = certificate(run(1, 1, &[value(e)], 6)?);
        assert_eq!(l[0], value(e / 2));
    }
    assert_eq!(run(1, 1, &[value(MAX_EXPONENT)], 6), Err(Error::Limit));
    // The next reduced pivot 1−10⁻³⁰⁷¹ has denominator greater than 8,192 bits.
    let over = [value(1023), value(-1024), value(-1024), point(1)];
    for p in [1, 1024] {
        assert!(matches!(run(2, 2, &over, p)?, Outcome::Certified { .. }));
    }
    let zero = Entry::singleton(D::from_parts(true, 0u8.into(), MAX_EXPONENT)?)?;
    let mut large = vec![zero; 16 * 16];
    for i in 0..16 {
        large[17 * i] = value(-1024);
    }
    let (lower, _) = certificate(run(16, 16, &large, 1)?);
    for i in 0..16 {
        assert_eq!(lower[17 * i], value(-512));
    }
    Ok(())
}
