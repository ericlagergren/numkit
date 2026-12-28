//! Check all four Moore–Penrose identities directly over the rationals.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]
#![cfg(any(feature = "ndarray", feature = "nalgebra"))]

use numkit::Rational as Q;
use numkit_arrays::{ExactMinimumNorm, ExactPseudoinverse, SolveError};

type Test = Result<(), Box<dyn std::error::Error>>;

#[derive(Debug, PartialEq)]
struct Report {
    p: Vec<Q>,
    rank: usize,
    x: Vec<Q>,
    rss: Q,
}

fn solve(m: usize, n: usize, a: &[Q], b: &[Q]) -> Result<Report, SolveError> {
    macro_rules! report {
        ($matrix:expr, $rhs:expr) => {{
            let matrix = $matrix;
            let inverse = matrix.exact_pseudoinverse()?;
            assert_eq!((inverse.matrix.nrows(), inverse.matrix.ncols()), (n, m));
            let fit = matrix.exact_minimum_norm(&$rhs)?;
            assert_eq!(fit.rank, inverse.rank);
            let mut p = Vec::new();
            for i in 0..n {
                for j in 0..m {
                    p.push(inverse.matrix[(i, j)].clone());
                }
            }
            Report {
                p,
                rank: inverse.rank,
                x: fit.coefficients.iter().cloned().collect(),
                rss: fit.residual_sum_squares,
            }
        }};
    }
    #[cfg(feature = "ndarray")]
    let nd = report!(
        ndarray::ArrayView2::from_shape((m, n), a).unwrap(),
        ndarray::ArrayView1::from(b)
    );
    #[cfg(feature = "nalgebra")]
    let na = report!(
        nalgebra::DMatrix::from_row_slice(m, n, a),
        nalgebra::DVector::from_row_slice(b)
    );
    #[cfg(all(feature = "ndarray", feature = "nalgebra"))]
    assert_eq!(nd, na);
    #[cfg(feature = "ndarray")]
    return Ok(nd);
    #[cfg(not(feature = "ndarray"))]
    Ok(na)
}

fn product(m: usize, k: usize, n: usize, a: &[Q], b: &[Q]) -> Vec<Q> {
    let mut data = Vec::new();
    for i in 0..m {
        for j in 0..n {
            data.push((0..k).map(|r| &a[i * k + r] * &b[r * n + j]).sum());
        }
    }
    data
}

fn transpose(m: usize, n: usize, data: &[Q]) -> Vec<Q> {
    let mut out = Vec::new();
    for j in 0..n {
        for i in 0..m {
            out.push(data[i * n + j].clone());
        }
    }
    out
}

fn verify(m: usize, n: usize, a: &[Q], b: &[Q], rank: usize) -> Result<Report, SolveError> {
    let report = solve(m, n, a, b)?;
    let Report { p, x, rss, .. } = &report;
    assert_eq!(report.rank, rank);
    let ap = product(m, n, m, a, p);
    let pa = product(n, m, n, p, a);
    assert_eq!(product(m, m, n, &ap, a), a);
    assert_eq!(product(n, n, m, &pa, p), *p);
    assert_eq!(transpose(m, m, &ap), ap);
    assert_eq!(transpose(n, n, &pa), pa);
    assert_eq!(
        (0..m).map(|i| ap[i * m + i].clone()).sum::<Q>(),
        Q::from_integer(rank as i128)
    );

    // The residual is orthogonal to every column and x is in the row space.
    assert_eq!(product(n, m, 1, p, b), *x);
    assert_eq!(product(n, n, 1, &pa, x), *x);
    let r: Vec<_> = product(m, n, 1, a, x)
        .into_iter()
        .zip(b)
        .map(|(v, y)| v - y)
        .collect();
    assert_eq!(product(n, m, 1, &transpose(m, n, a), &r), vec![Q::ZERO; n]);
    assert_eq!(r.iter().map(|v| v * v).sum::<Q>(), *rss);
    Ok(report)
}

#[test]
fn rectangular_grid_with_independent_minor_ranks() -> Test {
    for mut seed in 0..729 {
        let a: [i128; 6] = core::array::from_fn(|_| {
            let x = seed % 3 - 1;
            seed /= 3;
            x
        });
        let rank = if (0..3).any(|i| {
            let j = (i + 1) % 3;
            a[i] * a[3 + j] != a[3 + i] * a[j]
        }) {
            2
        } else {
            usize::from(a != [0; 6])
        };
        let a = a.map(Q::from_integer);
        verify(2, 3, &a, &[1, -2].map(Q::from_integer), rank)?;
        verify(
            3,
            2,
            &transpose(2, 3, &a),
            &[1, -2, 3].map(Q::from_integer),
            rank,
        )?;
    }
    Ok(())
}

#[test]
fn deficient_inconsistent_and_underdetermined_fits() -> Test {
    let r = verify(
        2,
        2,
        &[1, 1, 2, 2].map(Q::from_integer),
        &[1, 3].map(Q::from_integer),
        1,
    )?;
    assert_eq!(
        r.p,
        [Q::new(1, 10)?, Q::new(1, 5)?, Q::new(1, 10)?, Q::new(1, 5)?]
    );
    assert_eq!(r.x, vec![Q::new(7, 10)?; 2]);
    assert_eq!(r.rss, Q::new(1, 5)?);
    let data = [1, 2, 2].map(Q::from_integer);
    assert_eq!(verify(1, 3, &data, &[Q::from_integer(9)], 1)?.x, data);
    Ok(())
}

#[test]
fn dependent_then_independent_columns_and_near_singularity() -> Test {
    let a = [0, 1, 3, 0, 0, 0, 0, 1, 0, 1, 3, 1, 0, 1, 3, -1].map(Q::from_integer);
    verify(
        4,
        4,
        &a,
        &[Q::new(1, 3)?, Q::new(1, 2)?, Q::new(-3, 7)?, Q::ONE],
        2,
    )?;
    let tiny = Q::new(1, 10_u128.pow(35))?;
    let a = [Q::ONE, Q::ONE, Q::ONE, Q::ONE + &tiny];
    let r = verify(2, 2, &a, &[Q::ZERO, tiny], 2)?;
    assert_eq!(r.x, [-Q::ONE, Q::ONE]);
    Ok(())
}

#[test]
fn zero_shapes_and_lengths() -> Test {
    let b = [3, -4].map(Q::from_integer);
    verify(0, 0, &[], &[], 0)?;
    assert_eq!(verify(0, 3, &[], &[], 0)?.x, vec![Q::ZERO; 3]);
    assert_eq!(verify(2, 0, &[], &b, 0)?.rss, Q::from_integer(25));
    assert_eq!(
        solve(2, 0, &[], &[]),
        Err(SolveError::Length {
            expected: 2,
            actual: 0
        })
    );
    Ok(())
}

#[cfg(feature = "ndarray")]
#[test]
fn reversed_views() -> Test {
    use ndarray::{arr1, arr2, s};
    let a = arr2(&[[1, 1], [2, 2]]).mapv(Q::from_integer);
    let b = arr1(&[1, 3]).mapv(Q::from_integer);
    let reversed = a.slice(s![..;-1,..]);
    let rhs = b.slice(s![..;-1]);
    assert_eq!(
        reversed.exact_pseudoinverse()?.matrix,
        a.exact_pseudoinverse()?.matrix.slice(s![..,..;-1])
    );
    assert_eq!(
        reversed.exact_minimum_norm(&rhs)?,
        a.exact_minimum_norm(&b)?
    );
    Ok(())
}

#[cfg(feature = "nalgebra")]
#[test]
fn static_shape_and_bad_length() -> Test {
    use nalgebra::{SMatrix, SVector};
    let data = [1, 2, 2].map(Q::from_integer);
    let a = SMatrix::<Q, 1, 3>::from_row_slice(&data);
    let b = SVector::<Q, 1>::new(Q::from_integer(9));
    assert_eq!(a.exact_minimum_norm(&b)?.coefficients.as_slice(), data);
    assert_eq!(a.exact_pseudoinverse()?.matrix[(2, 0)], Q::new(2, 9)?);
    let bad = SVector::<Q, 2>::new(Q::ZERO, Q::ONE);
    assert_eq!(
        a.exact_minimum_norm(&bad),
        Err(SolveError::Length {
            expected: 1,
            actual: 2
        })
    );
    Ok(())
}
