//! Uniform full-column-rank least-squares verification.
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]

use numkit::{Decimal as D, Interval, MAX_EXPONENT, Rational as Q};
use numkit_arrays::{
    LeastSquaresEnclosure, SolveError, Verification, VerificationError, VerifiedLeastSquares,
};

type Entry = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;
type ResultKind = Verification<LeastSquaresEnclosure<Vec<Entry>>>;
type Outcome = Result<ResultKind, VerificationError>;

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

fn run(m: usize, n: usize, data: &[Entry], rhs: &[Entry], precision: usize) -> Outcome {
    #[cfg(feature = "ndarray")]
    let nd = {
        let a = ndarray::ArrayView2::from_shape((m, n), data).unwrap();
        let b = ndarray::ArrayView1::from(rhs);
        a.verified_least_squares(&b, precision).map(collect)
    };
    #[cfg(feature = "nalgebra")]
    let na = {
        let a = nalgebra::DMatrix::from_row_slice(m, n, data);
        let b = nalgebra::DVector::from_row_slice(rhs);
        a.verified_least_squares(&b, precision).map(collect)
    };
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
fn nonterminating_point_and_loss_round_once() -> Test {
    let a = [1, 0, 1, 1, 1, 2].map(point);
    let b = [1, 3, 6].map(point);
    let (bounds, q, rho) = certificate(run(3, 2, &a, &b, 2)?);
    assert_eq!((q, rho), (Q::ZERO, Q::ZERO));
    assert_eq!(bounds.coefficients, [pair(83, 84, 2), pair(25, 25, 1)]);
    assert_eq!(bounds.residual_sum_squares, pair(16, 17, 2));
    Ok(())
}

#[test]
fn uncertain_design_and_nonzero_midpoint_residual() -> Test {
    // A = [1,u]ᵀ and b = [0,1]ᵀ give a full-rank system for every u.
    // With |u|≤r the midpoint fit is 0. The only source of forcing
    // is Eᵀ|e|, and the defect bound is exactly r².
    let b = [point(0), point(1)];
    for k in [0, 500, 999, 1000, 1001] {
        let data = [point(1), pair(-k, k, 3)];
        let result = run(2, 1, &data, &b, 12)?;
        let r = Q::new(k, 1000)?;
        let defect = &r * &r;
        if k >= 1000 {
            assert_eq!(result, Verification::Unresolved { defect });
            continue;
        }
        let (bounds, q, rho) = certificate(result);
        assert_eq!(q, defect);
        assert_eq!(rho, r.checked_div(&(Q::ONE - &q))?);
        let x = r.checked_div(&(Q::ONE + &q))?;
        contains(&bounds.coefficients[0], &x);
        contains(&bounds.coefficients[0], &-&x);
        contains(
            &bounds.residual_sum_squares,
            &Q::ONE.checked_div(&(Q::ONE + q))?,
        );
        assert_eq!(bounds.residual_sum_squares.as_bounds().1, &D::ONE);
        if k == 500 {
            assert_eq!(
                bounds.residual_sum_squares.as_bounds().0,
                &D::new(444444444444, 12)
            );
        }
        if k == 999 {
            assert_eq!(bounds.residual_sum_squares.as_bounds().0, &D::ZERO);
        }
    }
    Ok(())
}

#[test]
fn component_radii_and_interpolation() -> Test {
    let design = [2, 0, 0, 1, 0, 0].map(point);
    let response = [pair(-1, 1, 0), pair(-2, 2, 0), pair(-3, 3, 0)];
    let (bounds, q, rho) = certificate(run(3, 2, &design, &response, 12)?);
    assert_eq!((q, rho), (Q::ZERO, Q::new(2, 1)?));
    assert_eq!(bounds.coefficients, [pair(-5, 5, 1), pair(-2, 2, 0)]);
    assert_eq!(bounds.residual_sum_squares, pair(0, 14, 0));

    // Every admissible square design interpolates its own response.
    let square = [pair(19, 21, 1), point(0), point(0), pair(9, 11, 1)];
    let (bounds, _, _) = certificate(run(2, 2, &square, &response[..2], 8)?);
    assert_eq!(bounds.residual_sum_squares, point(0));
    Ok(())
}

#[test]
fn every_corner_of_four_observations() -> Test {
    // Integer data in hundredths. Check all 2^12 assignments by
    // Cramer's rule and direct evaluation of the exact residual.
    let rows = [[12, 0, 7], [0, 12, -11], [12, 12, 35], [-12, 12, 2]];
    let mut a = Vec::new();
    let mut b = Vec::new();
    for [x, y, z] in rows {
        a.push(pair(x - 1, x + 1, 2));
        a.push(pair(y - 1, y + 1, 2));
        b.push(pair(z - 2, z + 2, 2));
    }
    let (bounds, q, rho) = certificate(run(4, 2, &a, &b, 9)?);
    // MᵀM = (432/10⁴)I, y = (10/9, 13/18), both components
    // of h equal 199/432. Only the second residual stays off zero.
    assert_eq!(q, Q::new(19, 54)?);
    assert_eq!(rho, Q::new(199, 280)?);
    assert_eq!(
        bounds.residual_sum_squares,
        Entry::new(D::new(346136111, 11), D::new(104922223, 9))?
    );
    for bits in 0..4096 {
        let sign = |j: usize| if bits & (1 << j) == 0 { -1i128 } else { 1 };
        let mut p = 0;
        let mut q = 0;
        let mut r = 0;
        let mut u = 0;
        let mut v = 0;
        let mut sampled = rows;
        for (i, row) in sampled.iter_mut().enumerate() {
            row[0] += sign(3 * i);
            row[1] += sign(3 * i + 1);
            row[2] += 2 * sign(3 * i + 2);
            let [x, y, z] = *row;
            p += x * x;
            q += x * y;
            r += y * y;
            u += x * z;
            v += y * z;
        }
        let det = p * r - q * q;
        assert!(det > 0);
        let first = r * u - q * v;
        let second = p * v - q * u;
        let loss = sampled
            .into_iter()
            .map(|[x, y, z]| (det * z - x * first - y * second).pow(2))
            .sum();
        contains(&bounds.coefficients[0], &Q::new(first, det.unsigned_abs())?);
        contains(
            &bounds.coefficients[1],
            &Q::new(second, det.unsigned_abs())?,
        );
        contains(
            &bounds.residual_sum_squares,
            &Q::new(loss, (100 * det).unsigned_abs().pow(2))?,
        );
    }
    Ok(())
}

#[test]
fn ill_conditioned_exact_fit_and_near_rank_loss() -> Test {
    let series = format!("1.{}1", "0".repeat(499));
    let perturbed = Entry::singleton(series.parse()?)?;
    let almost = [point(1), point(1), point(1), perturbed, point(1), point(1)];
    let rhs = [1, 2, 1].map(point);
    let (fit, q, rho) = certificate(run(3, 2, &almost, &rhs, 8)?);
    let large = D::from_parts(false, 1u8.into(), 500)?.to_rational()?;
    assert_eq!((q, rho), (Q::ZERO, Q::ZERO));
    contains(&fit.coefficients[0], &(Q::ONE - &large));
    contains(&fit.coefficients[1], &large);
    assert_eq!(fit.residual_sum_squares, point(0));

    let mut dependent = [1, 1, 1, 1, 1, 1].map(point);
    dependent[3] = pair(0, 2, 0);
    // The midpoint has identical columns. Other choices have full rank.
    assert_eq!(
        run(3, 2, &dependent, &rhs, 8)?,
        Verification::SingularMidpoint { column: 1 }
    );
    Ok(())
}

#[test]
fn empty_designs_and_wide_inputs() -> Test {
    let (fit, q, rho) = certificate(run(0, 0, &[], &[], 4)?);
    assert!(fit.coefficients.is_empty());
    assert_eq!(fit.residual_sum_squares, point(0));
    assert_eq!((q, rho), (Q::ZERO, Q::ZERO));
    let (fit, _, _) = certificate(run(2, 0, &[], &[pair(-3, -2, 0), pair(-1, 4, 0)], 4)?);
    assert!(fit.coefficients.is_empty());
    assert_eq!(fit.residual_sum_squares, pair(4, 25, 0));
    assert_eq!(
        run(0, 1, &[], &[], 8)?,
        Verification::SingularMidpoint { column: 0 }
    );
    assert_eq!(
        run(1, 2, &[point(1), point(2)], &[point(3)], 8)?,
        Verification::SingularMidpoint { column: 1 }
    );
    Ok(())
}

#[test]
fn response_length_endpoint_and_workspace_limits() -> Test {
    assert_eq!(
        run(1, 1, &[point(1)], &[], 6),
        Err(VerificationError::System(SolveError::Length {
            expected: 1,
            actual: 0
        }))
    );
    let limit = Err(VerificationError::Limit);
    assert!(run(33, 0, &[], &vec![point(0); 33], 6).is_ok());
    assert!(run(0, 17, &[], &[], 6).is_ok());
    assert_eq!(run(1, 1, &[point(1)], &[point(2)], 0), limit);
    assert_eq!(
        certificate(run(1, 1, &[point(1)], &[point(2)], 4097)?)
            .0
            .coefficients,
        [point(2)]
    );
    for e in [1024, -1025] {
        let x = Entry::singleton(D::from_parts(false, 1u8.into(), e)?)?;
        assert!(run(1, 1, core::slice::from_ref(&x), &[point(1)], 6).is_ok());
        assert!(run(1, 1, &[point(1)], &[x], 6).is_ok());
    }
    let bad = Entry::singleton(D::from_parts(false, 1u8.into(), MAX_EXPONENT)?)?;
    assert!(matches!(
        run(1, 1, core::slice::from_ref(&bad), &[point(1)], 6),
        Err(VerificationError::Arithmetic(_))
    ));
    assert!(matches!(
        run(1, 1, &[point(0)], &[bad], 6),
        Err(VerificationError::Arithmetic(_))
    ));
    let zero = Entry::singleton(D::from_parts(true, 0u8.into(), MAX_EXPONENT)?)?;
    let mut data = vec![zero; 32 * 16];
    for i in 0..16 {
        data[17 * i] = point(1);
    }
    let (fit, _, _) = certificate(run(32, 16, &data, &vec![point(1); 32], 4096)?);
    assert_eq!(fit.coefficients, vec![point(1); 16]);
    assert_eq!(fit.residual_sum_squares, point(16));
    Ok(())
}
