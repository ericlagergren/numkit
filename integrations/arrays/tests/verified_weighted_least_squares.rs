//! Interval-weighted fits at exact corners and repeated observations.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]

use numkit::{Decimal as D, Interval, MAX_EXPONENT, Rational as Q};
use numkit_arrays::{
    LeastSquaresEnclosure, Verification, VerificationError, VerifiedLeastSquares,
    VerifiedWeightedLeastSquares, WeightedLeastSquaresError as Error,
};

type Entry = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;
type ResultKind = Verification<LeastSquaresEnclosure<Vec<Entry>>>;
type Outcome = Result<ResultKind, Error>;

fn collect<V>(result: Verification<LeastSquaresEnclosure<V>>) -> ResultKind
where
    for<'a> &'a V: IntoIterator<Item = &'a Entry>,
{
    match result {
        Verification::Certified {
            bounds,
            defect,
            radius,
        } => Verification::Certified {
            bounds: LeastSquaresEnclosure {
                coefficients: (&bounds.coefficients).into_iter().cloned().collect(),
                residual_sum_squares: bounds.residual_sum_squares,
            },
            defect,
            radius,
        },
        Verification::SingularMidpoint { column } => Verification::SingularMidpoint { column },
        Verification::Unresolved { defect } => Verification::Unresolved { defect },
    }
}

fn run(
    m: usize,
    n: usize,
    data: &[Entry],
    rhs: &[Entry],
    weights: Option<&[Entry]>,
    precision: usize,
) -> Outcome {
    macro_rules! fit {
        ($matrix:expr,$rhs:expr) => {{
            let a = $matrix;
            let b = $rhs;
            if let Some(w) = weights {
                a.verified_weighted_least_squares(&b, w.iter(), precision)
                    .map(collect)
            } else {
                a.verified_least_squares(&b, precision)
                    .map(collect)
                    .map_err(Error::Verification)
            }
        }};
    }
    #[cfg(feature = "ndarray")]
    let nd = fit!(
        ndarray::ArrayView2::from_shape((m, n), data).unwrap(),
        ndarray::ArrayView1::from(rhs)
    );
    #[cfg(feature = "nalgebra")]
    let na = fit!(
        nalgebra::DMatrix::from_row_slice(m, n, data),
        nalgebra::DVector::from_row_slice(rhs)
    );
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

fn point(x: i128) -> Entry {
    Entry::singleton(x.into()).unwrap()
}

fn pair(x: i128, y: i128, scale: i32) -> Entry {
    Entry::new(D::new(x, scale), D::new(y, scale)).unwrap()
}

fn certificate(result: ResultKind) -> (LeastSquaresEnclosure<Vec<Entry>>, Q, Q) {
    let Verification::Certified {
        bounds,
        defect,
        radius,
    } = result
    else {
        panic!("expected certificate, got {result:?}");
    };
    assert!(defect < Q::ONE);
    assert!(radius >= Q::ZERO);
    assert!(bounds.residual_sum_squares.as_bounds().0 >= &D::ZERO);
    (bounds, defect, radius)
}

fn contains(range: &Entry, x: &Q) {
    let (a, b) = range.as_bounds();
    assert!(
        &a.to_rational().unwrap() <= x && x <= &b.to_rational().unwrap(),
        "{range:?} misses {x}"
    );
}

#[test]
fn uncertain_weight_and_nonzero_residual() -> Test {
    // y=2, e=(−2,1), no design or response uncertainty. The second
    // residual makes the fit move when only that weight changes.
    let a = [point(1), point(1)];
    let b = [point(0), point(3)];
    let weights = [point(1), pair(1, 3, 0)];
    let (fit, q, rho) = certificate(run(2, 1, &a, &b, Some(&weights), 6)?);
    assert_eq!(q, Q::new(1, 3)?);
    assert_eq!(rho, Q::new(1, 2)?);
    assert_eq!(fit.coefficients, [pair(15, 25, 1)]);
    assert_eq!(fit.residual_sum_squares, pair(25, 70, 1));
    for w in 10i128..=30 {
        let denom = (10 + w).unsigned_abs();
        contains(&fit.coefficients[0], &Q::new(3 * w, denom)?);
        contains(&fit.residual_sum_squares, &Q::new(9 * w, denom)?);
    }
    Ok(())
}

#[test]
fn exact_replication_and_unit_weights() -> Test {
    let a = [1, 0, 1, 1, 1, 2, -2, 3].map(point);
    let b = [1, 3, 6, 9].map(point);
    let weights = [2, 1, 3, 0].map(point);
    let weighted = run(4, 2, &a, &b, Some(&weights), 14)?;
    let mut rows = Vec::new();
    let mut response = Vec::new();
    for i in [0, 0, 1, 2, 2, 2] {
        rows.extend_from_slice(&a[2 * i..2 * i + 2]);
        response.push(b[i].clone());
    }
    assert_eq!(weighted, run(6, 2, &rows, &response, None, 14)?);
    let (_, q, rho) = certificate(weighted);
    assert_eq!((q, rho), (Q::ZERO, Q::ZERO));

    let mut a = a;
    let mut b = b;
    a[3] = pair(99, 101, 2);
    b[0] = pair(0, 2, 0);
    let unit = [1, 1, 1, 1].map(point);
    let result = run(4, 2, &a, &b, Some(&unit), 6)?;
    assert_eq!(result, run(4, 2, &a, &b, None, 6)?);
    let (_, q, rho) = certificate(result);
    assert!(q > Q::ZERO && rho > Q::ZERO);
    Ok(())
}

#[test]
fn zero_and_possibly_zero_rows() -> Test {
    let a = [1, 0, 0, 1].map(point);
    let b = [4, 3].map(point);
    let mut weights = [point(1), point(0)];
    assert_eq!(
        run(2, 2, &a, &b, Some(&weights), 8)?,
        Verification::SingularMidpoint { column: 1 }
    );
    weights[1] = pair(0, 2, 0);
    assert_eq!(
        run(2, 2, &a, &b, Some(&weights), 8)?,
        Verification::Unresolved { defect: Q::ONE }
    );
    // Even if the second row vanishes, the first identifies the fit.
    let (fit, q, _) = certificate(run(2, 1, &[point(1), point(1)], &b, Some(&weights), 8)?);
    assert_eq!(q, Q::new(1, 2)?);
    contains(&fit.coefficients[0], &Q::new(4, 1)?);
    contains(&fit.residual_sum_squares, &Q::ZERO);
    let zero = [0, 0].map(point);
    let (empty, _, _) = certificate(run(2, 0, &[], &b, Some(&zero), 8)?);
    assert!(empty.coefficients.is_empty());
    assert_eq!(empty.residual_sum_squares, point(0));
    assert_eq!(
        run(2, 1, &[point(1), point(1)], &b, Some(&zero), 8)?,
        Verification::SingularMidpoint { column: 0 }
    );
    let (no_columns, _, _) = certificate(run(2, 0, &[], &b, Some(&weights), 8)?);
    assert_eq!(no_columns.residual_sum_squares, pair(16, 34, 0));
    assert_eq!(
        run(0, 0, &[], &[], Some(&[]), 8)?,
        run(0, 0, &[], &[], None, 8)?
    );
    Ok(())
}

#[test]
fn joint_corners_of_weights_design_and_response() -> Test {
    let rows: [[i128; 4]; 3] = [[10, 10, 3, 10], [10, -10, 8, 10], [20, 0, -4, 10]];
    let mut a = Vec::new();
    let mut b = Vec::new();
    let mut weights = Vec::new();
    let unit = |x| pair(x - 1, x + 1, 0);
    for [x, y, z, w] in rows {
        a.extend([unit(x), unit(y)]);
        b.push(unit(z));
        weights.push(unit(w));
    }
    let (fit, q, rho) = certificate(run(3, 2, &a, &b, Some(&weights), 9)?);
    assert_eq!(q, Q::new(783, 1000)?);
    assert_eq!(rho, Q::new(5939, 4340)?);
    assert_eq!(fit.residual_sum_squares, pair(0, 130977, 2));
    // Cramer's rule on each exact weighted normal matrix, followed
    // by direct evaluation of its weighted residual sum of squares.
    for bits in 0..4096 {
        let mut p = 0;
        let mut q = 0;
        let mut r = 0;
        let mut u = 0;
        let mut v = 0;
        let mut sampled = rows;
        for (i, row) in sampled.iter_mut().enumerate() {
            for (j, value) in row.iter_mut().enumerate() {
                *value += if bits & (1 << (4 * i + j)) == 0 {
                    -1
                } else {
                    1
                };
            }
            let [x, y, z, w] = *row;
            p += w * x * x;
            q += w * x * y;
            r += w * y * y;
            u += w * x * z;
            v += w * y * z;
        }
        let det = p * r - q * q;
        assert!(det > 0);
        let x = r * u - q * v;
        let y = p * v - q * u;
        let rss = sampled
            .into_iter()
            .map(|[a, b, d, w]| w * (det * d - a * x - b * y).pow(2))
            .sum();
        contains(&fit.coefficients[0], &Q::new(x, det.unsigned_abs())?);
        contains(&fit.coefficients[1], &Q::new(y, det.unsigned_abs())?);
        contains(
            &fit.residual_sum_squares,
            &Q::new(rss, det.unsigned_abs().pow(2))?,
        );
    }
    Ok(())
}

#[test]
fn validation_including_omitted_rows() -> Test {
    let a = [point(1), point(1)];
    let b = [point(2), point(3)];
    assert_eq!(
        run(2, 1, &a, &b, Some(&[point(1)]), 8),
        Err(Error::Length {
            rows: 2,
            responses: 2,
            weights: 1
        })
    );
    assert_eq!(
        run(2, 1, &a, &b[..1], Some(&[point(1), point(0)]), 8),
        Err(Error::Length {
            rows: 2,
            responses: 1,
            weights: 2
        })
    );
    for bad in [point(-1), pair(-1, 2, 0)] {
        assert_eq!(
            run(2, 1, &a, &b, Some(&[point(1), bad]), 8),
            Err(Error::NegativeWeight { row: 1 })
        );
    }
    let zero = Entry::singleton(D::from_parts(true, 0u8.into(), MAX_EXPONENT)?)?;
    let w = [point(1), zero];
    let (fit, _, _) = certificate(run(2, 1, &a, &b, Some(&w), 8)?);
    assert_eq!(fit.coefficients, [point(2)]);
    assert_eq!(fit.residual_sum_squares, point(0));
    let limit = Err(Error::Verification(VerificationError::Limit));
    assert_eq!(run(2, 1, &a, &b, Some(&w), 0), limit);
    for exp in [-1025, 1024] {
        let x = Entry::singleton(D::from_parts(false, 1u8.into(), exp)?)?;
        let wide = [point(1), x];
        assert!(run(2, 1, &a, &b, Some(&wide), 8).is_ok());
        assert!(run(2, 1, &a, &wide, Some(&w), 8).is_ok());
        assert!(run(2, 1, &wide, &b, Some(&w), 8).is_ok());
    }
    let x = Entry::singleton(D::from_parts(false, 1u8.into(), MAX_EXPONENT)?)?;
    let bad = [point(1), x];
    assert!(matches!(
        run(2, 1, &a, &b, Some(&bad), 8),
        Err(Error::Verification(VerificationError::Arithmetic(_)))
    ));
    assert!(matches!(
        run(2, 1, &a, &bad, Some(&w), 8),
        Err(Error::Verification(VerificationError::Arithmetic(_)))
    ));
    assert!(matches!(
        run(2, 1, &bad, &b, Some(&w), 8),
        Err(Error::Verification(VerificationError::Arithmetic(_)))
    ));
    Ok(())
}
