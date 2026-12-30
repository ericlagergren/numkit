//! Independent residual and least-squares checks for restarted GMRES.
use numkit::Rational as Q;
use numkit_arrays::{CsrMatrix, GmresReport, GmresStop, SparseError, SparseSolveError};
type Test = Result<(), Box<dyn std::error::Error>>;

fn checked(
    a: &CsrMatrix<Q>,
    b: &[Q],
    tolerance: &Q,
    restart: usize,
    max_steps: usize,
) -> Result<GmresReport, SparseSolveError> {
    let report = a.gmres(b, tolerance, restart, max_steps)?;
    let c = a.clone().into_csc()?;
    assert_eq!(report, c.gmres(b, tolerance, restart, max_steps)?);
    let norm: Q = c
        .exact_matvec(&report.solution)?
        .into_iter()
        .zip(b)
        .map(|(v, y)| {
            let delta = v.into_inner() - y;
            &delta * &delta
        })
        .sum();
    assert_eq!(norm, report.residual_squared);
    assert_eq!(
        norm <= tolerance * tolerance,
        report.stop == GmresStop::Converged
    );
    assert!(report.steps <= max_steps);
    Ok(report)
}

#[test]
fn a_rotation_needs_a_zero_improvement_step() -> Test {
    let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![1, 0], vec![-Q::ONE, Q::ONE])?;
    let b = [Q::ONE, Q::ZERO];
    let first = checked(&a, &b, &Q::ZERO, 2, 1)?;
    assert_eq!(first.stop, GmresStop::StepLimit);
    assert_eq!(first.steps, 1);
    assert_eq!(first.residual_squared, Q::ONE);
    let solved = checked(&a, &b, &Q::ZERO, 2, 2)?;
    assert_eq!(solved.stop, GmresStop::Converged);
    assert_eq!(solved.steps, 2);
    assert_eq!(solved.solution, [Q::ZERO, -Q::ONE]);
    let stalled = checked(&a, &b, &Q::ZERO, 1, 2)?;
    assert_eq!(stalled.stop, GmresStop::Stagnation);
    assert_eq!(stalled.solution, first.solution);
    assert_eq!(stalled.steps, 1);
    assert_eq!(stalled.restarts, 0);
    Ok(())
}

#[test]
fn singular_invariant_subspace_and_compatible_response() -> Test {
    let a = CsrMatrix::new(2, 2, vec![0, 1, 1], vec![0], vec![Q::ONE])?;
    for b in [[Q::ZERO, Q::ONE], [Q::ONE, Q::ONE]] {
        let r = checked(&a, &b, &Q::ZERO, 2, 7)?;
        assert_eq!(r.stop, GmresStop::InvariantSubspace);
        assert_eq!(r.steps, usize::from(b[0] != Q::ZERO));
        assert_eq!(r.residual_squared, Q::ONE);
    }
    let r = checked(&a, &[Q::ONE, Q::ZERO], &Q::ZERO, 2, 7)?;
    assert_eq!(r.stop, GmresStop::Converged);
    assert_eq!(r.steps, 1);
    Ok(())
}

// Dense reference A = [[2,1,0],[0,1,1],[0,0,3]].
fn apply(v: &[Q; 3]) -> [Q; 3] {
    [
        Q::from_integer(2) * &v[0] + &v[1],
        &v[1] + &v[2],
        Q::from_integer(3) * &v[2],
    ]
}

fn dot(x: &[Q; 3], y: &[Q; 3]) -> Q {
    x.iter().zip(y).map(|(a, b)| a * b).sum()
}

fn determinant(a: &[[Q; 3]; 3], n: usize) -> Q {
    let minor = |i: usize, j: usize| &a[1][i] * &a[2][j] - &a[2][i] * &a[1][j];
    match n {
        1 => a[0][0].clone(),
        2 => &a[0][0] * &a[1][1] - &a[0][1] * &a[1][0],
        3 => &a[0][0] * minor(1, 2) - &a[0][1] * minor(0, 2) + &a[0][2] * minor(0, 1),
        _ => unreachable!(),
    }
}

// Cramer's rule for the least-squares problem on the original,
// non-orthogonalized Krylov columns of each full or partial cycle.
fn reference(b: &[Q; 3], restart: usize, steps: usize) -> [Q; 3] {
    let mut x = [Q::ZERO, Q::ZERO, Q::ZERO];
    for start in (0..steps).step_by(restart) {
        let n = (steps - start).min(restart);
        let ax = apply(&x);
        let r = core::array::from_fn(|i| &b[i] - &ax[i]);
        let ar = apply(&r);
        let aar = apply(&ar);
        let powers = [r, ar, aar.clone(), apply(&aar)];
        let gram =
            core::array::from_fn(|i| core::array::from_fn(|j| dot(&powers[i + 1], &powers[j + 1])));
        let denominator = determinant(&gram, n);
        assert_ne!(denominator, Q::ZERO);
        for column in 0..n {
            let mut replaced = gram.clone();
            for i in 0..n {
                replaced[i][column] = dot(&powers[i + 1], &powers[0]);
            }
            let coefficient = determinant(&replaced, n) / &denominator;
            for (value, v) in x.iter_mut().zip(&powers[column]) {
                *value += &coefficient * v;
            }
        }
    }
    x
}

#[test]
fn every_prefix_matches_exact_krylov_least_squares() -> Test {
    let a = CsrMatrix::new(
        3,
        3,
        vec![0, 2, 4, 5],
        vec![0, 1, 1, 2, 2],
        [2, 1, 1, 1, 3].map(Q::from_integer).to_vec(),
    )?;
    let b = [1, -1, 2].map(Q::from_integer);
    for restart in 1..=3 {
        for steps in 0..=if restart == 3 { 3 } else { 5 } {
            let r = checked(&a, &b, &Q::ZERO, restart, steps)?;
            assert_eq!(r.solution, reference(&b, restart, steps));
            assert_eq!(r.steps, steps);
            assert_eq!(r.restarts, steps.saturating_sub(1) / restart);
            assert_eq!(
                r.stop,
                if steps == 3 && restart == 3 {
                    GmresStop::Converged
                } else {
                    GmresStop::StepLimit
                }
            );
        }
    }
    let r = checked(&a, &b, &Q::ZERO, usize::MAX, usize::MAX)?;
    assert_eq!(r.steps, 3);
    assert_eq!(r.stop, GmresStop::Converged);
    Ok(())
}

#[test]
fn inputs_and_exact_memory_limits() -> Test {
    use SparseSolveError::{NegativeTolerance, NonSquare, Storage, ZeroRestart};
    let empty = CsrMatrix::new(0, 0, vec![0], vec![], vec![])?;
    let r = empty.gmres_with_limit(&[], &Q::ZERO, usize::MAX, usize::MAX, 0)?;
    assert_eq!(r.stop, GmresStop::Converged);
    assert_eq!(r.steps, 0);
    assert_eq!(empty.gmres(&[], &Q::ZERO, 0, 1), Err(ZeroRestart));
    let nonsquare = CsrMatrix::new(1, 2, vec![0, 0], vec![], vec![])?;
    assert_eq!(
        nonsquare.gmres(&[], &Q::ZERO, 1, 1),
        Err(NonSquare {
            rows: 1,
            columns: 2
        })
    );
    let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![0, 1], vec![Q::ONE, Q::ONE])?;
    let b = [3, 4].map(Q::from_integer);
    assert_eq!(a.gmres(&b, &-Q::ONE, 1, 1), Err(NegativeTolerance));
    assert_eq!(
        a.gmres(&[], &Q::ZERO, 1, 1),
        Err(Storage(SparseError::Length {
            expected: 2,
            actual: 0
        }))
    );
    assert_eq!(
        checked(&a, &b, &Q::from_integer(5), 1, 0)?.stop,
        GmresStop::Converged
    );
    let required = 8 * size_of::<Q>();
    let limit = required - 1;
    assert_eq!(
        a.gmres_with_limit(&b, &Q::ZERO, usize::MAX, 1, limit),
        Err(Storage(SparseError::Limit { required, limit }))
    );
    assert_eq!(
        a.gmres_with_limit(&b, &Q::ZERO, usize::MAX, 1, required)?
            .solution,
        b
    );
    let n = 4096;
    let large = CsrMatrix::new(n, n, vec![0; n + 1], vec![], vec![])?;
    assert!(matches!(
        large.gmres_with_limit(&vec![Q::ONE; n], &Q::ZERO, n, n, 1024),
        Err(Storage(SparseError::Limit { .. }))
    ));
    Ok(())
}
