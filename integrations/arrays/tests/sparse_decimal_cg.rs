//! True residuals and rounded updates in sparse decimal CG.
use numkit::{Decimal as D, Rational as Q};
use numkit_arrays::{CsrMatrix, DecimalCgReport, DecimalCgStop, SparseError, SparseSolveError};

type Test = Result<(), Box<dyn std::error::Error>>;

fn integer(n: i128) -> D {
    D::new(n, 0)
}

fn checked(
    a: &CsrMatrix<D>,
    b: &[D],
    tolerance: &D,
    steps: usize,
    precision: usize,
) -> Result<DecimalCgReport, Box<dyn std::error::Error>> {
    let r = a.conjugate_gradient_at(b, tolerance, steps, precision)?;
    let c = a.clone().into_csc()?;
    assert_eq!(c.conjugate_gradient_at(b, tolerance, steps, precision)?, r);
    assert!(r.steps <= steps);
    assert_eq!(r.solution.len(), b.len());

    // Scatter the returned solution by columns into a fresh copy of b.
    let mut residual = b
        .iter()
        .map(D::to_rational)
        .collect::<Result<Vec<_>, _>>()?;
    for (x, bounds) in r.solution.iter().zip(c.offsets().windows(2)) {
        assert!(x.precision() <= precision);
        let q = x.to_rational()?;
        for k in bounds[0]..bounds[1] {
            residual[c.indices()[k]] -= c.values()[k].to_rational()? * &q;
        }
    }
    let squared: Q = residual.iter().map(|z| z * z).sum();
    assert_eq!(r.residual_squared, squared);
    let target = tolerance.to_rational()?;
    assert_eq!(
        squared <= &target * &target,
        r.stop == DecimalCgStop::Converged
    );
    Ok(r)
}

#[test]
fn true_residual_after_a_rounded_line_search() -> Test {
    let a = CsrMatrix::new(1, 1, vec![0, 1], vec![0], vec![integer(3)])?;
    let first = checked(&a, &[D::ONE], &D::ZERO, 1, 3)?;
    assert_eq!(first.stop, DecimalCgStop::StepLimit);
    assert_eq!(first.solution, [D::new(333, 3)]);
    assert_eq!(first.residual_squared, Q::new(1, 1_000_000)?);
    // A scalar has no remaining conjugate direction after the first step.
    let stalled = checked(&a, &[D::ONE], &D::ZERO, 2, 3)?;
    assert_eq!(stalled.stop, DecimalCgStop::Stagnation);
    assert_eq!(stalled.steps, 1);
    let met = checked(&a, &[D::ONE], &D::new(1, 3), 1, 3)?;
    assert_eq!(met.stop, DecimalCgStop::Converged);
    assert_eq!(met.steps, 1);

    // The initial p is 1. Using rᵀr instead of rᵀp would round x to 2.
    let identity = CsrMatrix::new(1, 1, vec![0, 1], vec![0], vec![D::ONE])?;
    let r = checked(&identity, &[D::new(149, 2)], &D::ZERO, 2, 1)?;
    assert_eq!(r.solution, [D::ONE]);
    assert_eq!(r.residual_squared, Q::new(2401, 10000)?);
    assert_eq!(r.stop, DecimalCgStop::Stagnation);
    for (b, x) in [(15, 2), (25, 2), (-15, -2), (-25, -2)] {
        assert_eq!(
            checked(&identity, &[D::new(b, 1)], &D::ZERO, 1, 1)?.solution,
            [integer(x)]
        );
    }
    Ok(())
}

#[test]
fn convergence_can_take_more_than_n_updates() -> Test {
    let a = CsrMatrix::new(
        3,
        3,
        vec![0, 2, 5, 7],
        vec![0, 1, 0, 1, 2, 1, 2],
        [2, -1, -1, 2, -1, -1, 2].map(integer).to_vec(),
    )?;
    let b = [D::ONE, D::ZERO, D::ZERO];
    for (steps, (x, num, den)) in [
        ([0, 0, 0], 1, 1),
        ([50, 0, 0], 1, 4),
        ([67, 33, 0], 1091, 10000),
        ([74, 50, 25], 1, 2000),
        ([75, 50, 25], 0, 1),
    ]
    .into_iter()
    .enumerate()
    {
        let r = checked(&a, &b, &D::ZERO, steps, 2)?;
        assert_eq!(r.solution, x.map(|y| D::new(y, 2)));
        assert_eq!(r.steps, steps);
        assert_eq!(r.residual_squared, Q::new(num, den)?);
        assert_eq!(
            r.stop,
            if steps < 4 {
                DecimalCgStop::StepLimit
            } else {
                DecimalCgStop::Converged
            }
        );
    }
    Ok(())
}

#[test]
fn unchanged_update_and_rounding_cycle() -> Test {
    let a = CsrMatrix::new(
        3,
        3,
        vec![0, 3, 6, 9],
        vec![0, 1, 2, 0, 1, 2, 0, 1, 2],
        [7, -2, 1, -2, 10, 3, 1, 3, 6].map(integer).to_vec(),
    )?;
    let b = [D::new(1255, 3), D::new(-617, 2), D::new(33, 2)];
    let before = checked(&a, &b, &D::ZERO, 3, 2)?;
    let after = checked(&a, &b, &D::ZERO, 8, 2)?;
    assert_eq!(before.solution, [-11, -78, 46].map(|x| D::new(x, 2)));
    assert_eq!(before.solution, after.solution);
    assert_eq!(after.residual_squared, Q::new(53, 40000)?);
    assert_eq!(after.stop, DecimalCgStop::Stagnation);
    assert_eq!(after.steps, 4);

    let a = CsrMatrix::new(
        2,
        2,
        vec![0, 2, 4],
        vec![0, 1, 0, 1],
        [4, 1, 1, 3].map(integer).to_vec(),
    )?;
    let b = [D::ONE, integer(2)];
    let first = checked(&a, &b, &D::ZERO, 3, 2)?;
    let repeated = checked(&a, &b, &D::ZERO, 5, 2)?;
    assert_eq!(first.solution, repeated.solution);
    assert_eq!(first.residual_squared, Q::new(1, 10000)?);
    assert_eq!(repeated.steps, 5);
    assert_eq!(repeated.stop, DecimalCgStop::StepLimit);
    Ok(())
}

#[test]
fn curvature_and_initial_convergence() -> Test {
    let a = CsrMatrix::new(
        2,
        2,
        vec![0, 2, 3],
        vec![0, 1, 1],
        vec![integer(-1), D::new(0, i32::MIN), D::ZERO],
    )?;
    let b = [integer(3), integer(4)];
    let met = checked(&a, &b, &integer(5), 0, 1)?;
    assert_eq!(met.steps, 0);
    assert_eq!(met.stop, DecimalCgStop::Converged);
    for (b, curvature) in [(b, -9), ([D::ZERO, D::ONE], 0)] {
        let r = checked(&a, &b, &D::ZERO, 1, 1)?;
        assert_eq!(
            r.stop,
            DecimalCgStop::NonPositiveCurvature {
                curvature: Q::from_integer(curvature)
            }
        );
        assert_eq!(r.steps, 0);
        assert_eq!(r.solution, [D::ZERO, D::ZERO]);
    }
    Ok(())
}

#[test]
fn validate_shape_symmetry_and_workspace() -> Test {
    use SparseSolveError::{Asymmetric, NegativeTolerance, NonSquare, Storage};
    let empty = CsrMatrix::new(0, 0, vec![0], vec![], vec![])?;
    assert_eq!(
        empty
            .conjugate_gradient_at_with_limit(&[], &D::ZERO, 0, 1, 0)?
            .stop,
        DecimalCgStop::Converged
    );
    let wide = CsrMatrix::new(1, 2, vec![0, 0], vec![], vec![])?;
    assert_eq!(
        wide.conjugate_gradient_at(&[], &D::ZERO, 1, 1),
        Err(NonSquare {
            rows: 1,
            columns: 2
        })
    );
    let bad = CsrMatrix::new(2, 2, vec![0, 1, 1], vec![1], vec![D::ONE])?;
    let b = [D::ONE, D::ZERO];
    assert_eq!(
        bad.conjugate_gradient_at(&b, &D::ZERO, 0, 1),
        Err(Asymmetric { row: 0, column: 1 })
    );
    assert_eq!(
        bad.into_csc()?.conjugate_gradient_at(&b, &D::ZERO, 0, 1),
        Err(Asymmetric { row: 0, column: 1 })
    );
    let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![0, 1], vec![D::ONE, D::ONE])?;
    assert_eq!(
        a.conjugate_gradient_at(&[], &D::ZERO, 0, 1),
        Err(Storage(SparseError::Length {
            expected: 2,
            actual: 0
        }))
    );
    assert_eq!(
        a.conjugate_gradient_at(&b, &-D::ONE, 1, 1),
        Err(NegativeTolerance)
    );
    let required = 12 * size_of::<Q>() + 2 * size_of::<D>();
    let limit = required - 1;
    assert_eq!(
        a.conjugate_gradient_at_with_limit(&b, &D::ZERO, 1, 1, limit),
        Err(Storage(SparseError::Limit { required, limit }))
    );
    assert_eq!(
        a.conjugate_gradient_at_with_limit(&b, &D::ZERO, 1, 1, required)?
            .solution,
        b
    );
    Ok(())
}

#[test]
fn decimal_limits_and_extreme_nonzero_directions() -> Test {
    use SparseSolveError::{DecimalLimit, NonFinite};
    let a = CsrMatrix::new(1, 1, vec![0, 1], vec![0], vec![D::ONE])?;
    for p in [0, usize::MAX] {
        assert_eq!(
            a.conjugate_gradient_at(&[D::ONE], &D::ZERO, 1, p),
            Err(DecimalLimit)
        );
    }
    assert_eq!(
        checked(&a, &[D::ONE], &D::ZERO, 1, 4097)?.stop,
        DecimalCgStop::Converged
    );
    for v in [D::NAN, D::INFINITY] {
        let bad = CsrMatrix::new(1, 1, vec![0, 1], vec![0], vec![v.clone()])?;
        assert_eq!(
            bad.conjugate_gradient_at(&[D::ZERO], &D::ZERO, 0, 1),
            Err(NonFinite)
        );
        assert_eq!(
            a.conjugate_gradient_at(&[D::ZERO], &v, 0, 1),
            Err(NonFinite)
        );
        assert_eq!(
            a.conjugate_gradient_at(&[v], &D::ZERO, 0, 1),
            Err(NonFinite)
        );
    }
    for v in [D::new(1, 1025), D::new(1, -1025), "1".repeat(1025).parse()?] {
        assert_eq!(
            checked(&a, &[v], &D::ZERO, 1, 1025)?.stop,
            DecimalCgStop::Converged
        );
    }
    assert_eq!(
        checked(&a, &["9".repeat(1024).parse()?], &D::ZERO, 1, 4096)?.stop,
        DecimalCgStop::Converged
    );
    // The second direction has a first coordinate near −10⁻⁵¹²⁰, past the old 4096 cap.
    let b = [D::new(1, -1024), D::new(1, 1024)];
    let a = CsrMatrix::new(2, 2, vec![0, 1, 2], vec![0, 1], b.to_vec())?;
    assert_eq!(
        checked(&a, &b, &D::ZERO, 1, 32)?.stop,
        DecimalCgStop::StepLimit
    );
    assert_eq!(
        checked(&a, &b, &D::ZERO, 2, 32)?.stop,
        DecimalCgStop::Converged
    );
    Ok(())
}
