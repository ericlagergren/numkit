//! Exact sparse iterations, stopping criteria and failed steps.
use numkit::Rational as Q;
use numkit_arrays::{CgReport, CgStop, CscMatrix, CsrMatrix, SparseError, SparseSolveError};

type Test = Result<(), Box<dyn std::error::Error>>;

fn tridiagonal(n: usize) -> Result<CsrMatrix<Q>, SparseError> {
    let mut rows = vec![0];
    let mut indices = Vec::new();
    let mut entries = Vec::new();
    for i in 0..n {
        if i > 0 {
            indices.push(i - 1);
            entries.push(-Q::ONE);
        }
        indices.push(i);
        entries.push(Q::from_integer(2));
        if i + 1 < n {
            indices.push(i + 1);
            entries.push(-Q::ONE);
        }
        rows.push(indices.len());
    }
    CsrMatrix::new(n, n, rows, indices, entries)
}

// Recompute the residual independently with the sparse product API.
fn checked(
    a: &CsrMatrix<Q>,
    b: &[Q],
    tolerance: &Q,
    limit: usize,
) -> Result<CgReport, SparseSolveError> {
    let report = a.conjugate_gradient(b, tolerance, limit)?;
    let c = a.clone().into_csc()?;
    assert_eq!(report, c.conjugate_gradient(b, tolerance, limit)?);
    assert_eq!(report.solution.len(), b.len());
    let norm: Q = c
        .exact_matvec(&report.solution)?
        .into_iter()
        .zip(b)
        .map(|(state, rhs)| {
            let r = rhs - state.into_inner();
            &r * &r
        })
        .sum();
    assert_eq!(report.residual_squared, norm);
    assert_eq!(
        matches!(report.stop, CgStop::Converged),
        norm <= tolerance * tolerance
    );
    assert!(report.steps <= limit.min(b.len()));
    Ok(report)
}

#[test]
fn direct_witness_and_absolute_tolerance() -> Test {
    let a = CsrMatrix::new(
        2,
        2,
        vec![0, 2, 4],
        vec![0, 1, 0, 1],
        vec![4, 1, 1, 3].into_iter().map(Q::from_integer).collect(),
    )?;
    let b = [1, 2].map(Q::from_integer);
    let first = checked(&a, &b, &Q::new(1, 2)?, 1)?;
    assert_eq!(first.stop, CgStop::StepLimit);
    assert_eq!(first.steps, 1);
    assert_eq!(first.solution, [Q::new(1, 4)?, Q::new(1, 2)?]);
    assert_eq!(first.residual_squared, Q::new(5, 16)?);
    let loose = checked(&a, &b, &Q::new(3, 5)?, 1)?;
    assert_eq!(loose.stop, CgStop::Converged);
    assert_eq!(loose.solution, first.solution);
    let solved = checked(&a, &b, &Q::ZERO, 2)?;
    assert_eq!(solved.stop, CgStop::Converged);
    assert_eq!(solved.steps, 2);
    assert_eq!(solved.solution, [Q::new(1, 11)?, Q::new(7, 11)?]);
    Ok(())
}

#[test]
fn discrete_poisson_with_every_budget() -> Test {
    let n = 21;
    let a = tridiagonal(n)?;
    let mut b = vec![Q::ZERO; n];
    b[0] = Q::ONE;
    // After k steps x equals the exact solve on the leading k×k
    // block, and the one remaining residual coordinate is 1/(k+1).
    for steps in 0..=n {
        let report = checked(&a, &b, &Q::ZERO, steps)?;
        assert_eq!(report.steps, steps);
        let denom = (steps + 1) as u128;
        for (i, x) in report.solution.iter().enumerate() {
            let numerator = steps.saturating_sub(i);
            assert_eq!(*x, Q::new(numerator as i128, denom)?);
        }
        if steps < n {
            assert_eq!(report.stop, CgStop::StepLimit);
            assert_eq!(report.residual_squared, Q::new(1, denom * denom)?);
        } else {
            assert_eq!(report.stop, CgStop::Converged);
        }
    }
    let equal = checked(&a, &b, &Q::new(1, 7)?, usize::MAX)?;
    assert_eq!(equal.steps, 6);
    assert_eq!(equal.stop, CgStop::Converged);
    let all = checked(&a, &vec![Q::ONE; n], &Q::ZERO, usize::MAX)?;
    assert_eq!(all.steps, n.div_ceil(2));
    for (i, x) in all.solution.iter().enumerate() {
        assert_eq!(*x, Q::new(((i + 1) * (n - i)) as i128, 2)?);
    }
    Ok(())
}

#[test]
fn nonpositive_curvature_keeps_last_completed_update() -> Test {
    let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![0, 1], vec![Q::ONE, -Q::ONE])?;
    for (b, curvature) in [([1, 1], 0), ([1, 2], -3)] {
        let report = checked(&a, &b.map(Q::from_integer), &Q::ZERO, 2)?;
        assert_eq!(
            report.stop,
            CgStop::NonPositiveCurvature {
                curvature: Q::from_integer(curvature)
            }
        );
        assert_eq!(report.steps, 0);
        assert_eq!(report.solution, vec![Q::ZERO; 2]);
    }
    let b = [2, 1].map(Q::from_integer);
    let first = checked(&a, &b, &Q::ZERO, 1)?;
    let final_report = checked(&a, &b, &Q::ZERO, 20)?;
    assert_eq!(final_report.steps, 1);
    assert_eq!(final_report.solution, first.solution);
    assert_eq!(final_report.residual_squared, Q::new(80, 9)?);
    assert_eq!(
        final_report.stop,
        CgStop::NonPositiveCurvature {
            curvature: Q::new(-400, 27)?
        }
    );
    Ok(())
}

#[test]
fn empty_shape_zero_steps_and_explicit_zeros() -> Test {
    let empty = tridiagonal(0)?;
    let result = empty.conjugate_gradient_with_limit(&[], &Q::ZERO, 0, 0)?;
    assert_eq!(result.steps, 0);
    assert_eq!(result.stop, CgStop::Converged);
    assert!(result.solution.is_empty());
    let a = CsrMatrix::new(
        2,
        2,
        vec![0, 2, 3],
        vec![0, 1, 1],
        vec![Q::ONE, Q::ZERO, Q::ONE],
    )?;
    let b = [3, 4].map(Q::from_integer);
    assert_eq!(
        checked(&a, &b, &Q::from_integer(5), 0)?.stop,
        CgStop::Converged
    );
    assert_eq!(checked(&a, &b, &Q::ZERO, 0)?.stop, CgStop::StepLimit);
    assert_eq!(checked(&a, &b, &Q::ZERO, 1)?.solution, b);
    let zero = checked(&a, &[Q::ZERO, Q::ZERO], &Q::ZERO, 20)?;
    assert_eq!(zero.steps, 0);
    Ok(())
}

#[test]
fn validate_shape_symmetry_and_memory() -> Test {
    use SparseSolveError::{Asymmetric, NegativeTolerance, NonSquare, Storage};
    let c = CscMatrix::new(3, 1, vec![0, 0], vec![], vec![])?;
    assert_eq!(
        c.conjugate_gradient(&[], &Q::ZERO, 0),
        Err(NonSquare {
            rows: 3,
            columns: 1
        })
    );
    let b = [Q::ONE, Q::ONE];
    let one_sided = CsrMatrix::new(2, 2, vec![0, 1, 1], vec![1], vec![Q::ONE])?;
    assert_eq!(
        one_sided.conjugate_gradient(&b, &Q::ZERO, 0),
        Err(Asymmetric { row: 0, column: 1 })
    );
    assert_eq!(
        one_sided.transpose().conjugate_gradient(&b, &Q::ZERO, 1),
        Err(Asymmetric { row: 1, column: 0 })
    );
    let unequal = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![1, 0], vec![Q::ONE, -Q::ONE])?;
    assert_eq!(
        unequal.conjugate_gradient(&b, &Q::ZERO, 2),
        Err(Asymmetric { row: 0, column: 1 })
    );
    let a = tridiagonal(2)?;
    assert_eq!(
        a.conjugate_gradient(&b, &-Q::ONE, 2),
        Err(NegativeTolerance)
    );
    assert_eq!(
        a.conjugate_gradient(&[], &Q::ZERO, 2),
        Err(Storage(SparseError::Length {
            expected: 2,
            actual: 0
        }))
    );
    let required = 8 * size_of::<Q>();
    let limit = required - 1;
    assert_eq!(
        a.conjugate_gradient_with_limit(&b, &Q::ZERO, 2, limit),
        Err(Storage(SparseError::Limit { required, limit }))
    );
    assert_eq!(
        a.conjugate_gradient_with_limit(&b, &Q::ZERO, 2, required)?
            .solution,
        b
    );
    Ok(())
}

#[test]
fn sparse_order_without_a_dense_workspace() -> Test {
    let n = 20_000;
    let a = CsrMatrix::new(
        n,
        n,
        (0..=n).collect(),
        (0..n).collect(),
        vec![Q::from_integer(3); n],
    )?;
    let y = a.conjugate_gradient(&vec![Q::ONE; n], &Q::ZERO, 1)?;
    assert_eq!(y.stop, CgStop::Converged);
    assert_eq!(y.solution, vec![Q::new(1, 3)?; n]);
    Ok(())
}
