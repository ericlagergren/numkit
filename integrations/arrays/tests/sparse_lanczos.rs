//! Exact and irrational Ritz values and error certificates.
use numkit::Rational as Q;
use numkit_arrays::{
    CsrMatrix, LanczosReport, LanczosStop, RitzEstimate, SparseError, SparseSolveError,
};
type Test = Result<(), Box<dyn std::error::Error>>;

fn checked(
    a: &CsrMatrix<Q>,
    seed: &[Q],
    steps: usize,
    bisections: usize,
) -> Result<LanczosReport, SparseSolveError> {
    let r = a.lanczos(seed, steps, bisections)?;
    assert_eq!(a.clone().into_csc()?.lanczos(seed, steps, bisections)?, r);
    assert_eq!(r.diagonal.len(), r.estimates.len());
    assert_eq!(r.steps(), r.off_diagonal_squared.len() + 1);
    assert!(r.off_diagonal_squared.iter().all(|x| x > &Q::ZERO));
    assert_eq!(
        r.stop == LanczosStop::InvariantSubspace,
        r.coupling_squared == Q::ZERO
    );
    Ok(r)
}

#[test]
fn exact_ritz_values_and_trailing_coordinates() -> Test {
    // The leading 3×3 has eigenvalues −5, 0 and 5. Their unit
    // eigenvectors have squared last coordinates 8/25, 9/25, 8/25.
    let a = CsrMatrix::new(
        4,
        4,
        vec![0, 1, 3, 5, 6],
        vec![1, 0, 2, 1, 3, 2],
        [3, 3, 4, 4, 4, 4].map(Q::from_integer).to_vec(),
    )?;
    let seed = [Q::ONE, Q::ZERO, Q::ZERO, Q::ZERO];
    let one = checked(&a, &seed, 1, 0)?;
    assert_eq!(one.estimates[0].lower, Q::ZERO);
    assert_eq!(one.estimates[0].upper, Q::ZERO);
    assert_eq!(one.estimates[0].residual_squared_upper, Q::from_integer(9));
    // D₁(0) vanishes between opposite signs of D₀ and D₂.
    let two = checked(&a, &seed, 2, 4)?;
    for (e, x) in two.estimates.iter().zip([-3, 3]) {
        assert_eq!(e.lower, Q::from_integer(x));
        assert_eq!(e.upper, e.lower);
        assert_eq!(e.residual_squared_upper, Q::from_integer(8));
    }
    let coarse = checked(&a, &seed, 3, 0)?;
    for e in coarse.estimates {
        assert_eq!(
            (e.lower, e.upper),
            (Q::from_integer(-8), Q::from_integer(8))
        );
        assert_eq!(e.residual_squared_upper, Q::from_integer(80));
    }
    let r = checked(&a, &seed, 3, 4)?;
    assert_eq!(r.diagonal, [Q::ZERO, Q::ZERO, Q::ZERO]);
    assert_eq!(r.off_diagonal_squared, [9, 16].map(Q::from_integer));
    assert_eq!(r.coupling_squared, Q::from_integer(16));
    assert_eq!(r.stop, LanczosStop::StepLimit);
    for (e, (x, num)) in r.estimates.iter().zip([(-5, 128), (0, 144), (5, 128)]) {
        assert_eq!(e.lower, Q::from_integer(x));
        assert_eq!(e.upper, e.lower);
        assert_eq!(e.residual_squared_upper, Q::new(num, 25)?);
    }
    Ok(())
}

#[test]
fn repeated_spectrum_hull_endpoints_and_orthogonal_seed() -> Test {
    let a = CsrMatrix::new(
        4,
        4,
        vec![0, 1, 2, 3, 4],
        vec![0, 1, 2, 3],
        [-3, -3, 4, 4].map(Q::from_integer).to_vec(),
    )?;
    let r = checked(&a, &[Q::ONE, Q::ONE, Q::ONE, Q::ONE], 4, 0)?;
    assert_eq!(r.stop, LanczosStop::InvariantSubspace);
    assert_eq!(r.diagonal, [Q::new(1, 2)?, Q::new(1, 2)?]);
    assert_eq!(r.off_diagonal_squared, [Q::new(49, 4)?]);
    for (e, x) in r.estimates.iter().zip([-3, 4]) {
        assert_eq!(e.lower, Q::from_integer(x));
        assert_eq!(e.upper, e.lower);
        assert_eq!(e.residual_squared_upper, Q::ZERO);
    }
    let seed = [0, 0, 3, 4].map(Q::from_integer);
    let r = checked(&a, &seed, 4, 0)?;
    assert_eq!(r.stop, LanczosStop::InvariantSubspace);
    assert_eq!(r.diagonal, [Q::from_integer(4)]);
    Ok(())
}

fn square(x: &Q) -> Q {
    x * x
}

#[test]
fn invariant_irrational_roots_keep_midpoint_error() -> Test {
    // The full projection has spectrum 2 − √2, 2, 2 + √2.
    let a = CsrMatrix::new(
        3,
        3,
        vec![0, 2, 5, 7],
        vec![0, 1, 0, 1, 2, 1, 2],
        [2, -1, -1, 2, -1, -1, 2].map(Q::from_integer).to_vec(),
    )?;
    let r = checked(&a, &[Q::ONE, Q::ZERO, Q::ZERO], 64, 128)?;
    assert_eq!(r.stop, LanczosStop::InvariantSubspace);
    assert_eq!(r.steps(), 3);
    let two = Q::from_integer(2);
    for (i, e) in r.estimates.iter().enumerate() {
        let width = &e.upper - &e.lower;
        assert_eq!(e.residual_squared_upper, square(&(&width / &two)));
        if i == 1 {
            assert_eq!(e.lower, two);
            assert_eq!(e.upper, two);
        } else {
            assert_eq!(width, Q::new(1, 1 << 126)?);
            let (near, far) = if i == 0 {
                (&e.upper, &e.lower)
            } else {
                (&e.lower, &e.upper)
            };
            assert!(square(&(near - &two)) < two);
            assert!(square(&(far - &two)) > two);
        }
    }
    Ok(())
}

#[test]
fn residual_bounds_witness_the_original_spectrum() -> Test {
    let spectrum = [-5, -1, 3, 4, 10].map(Q::from_integer);
    let a = CsrMatrix::new(5, 5, (0..=5).collect(), (0..5).collect(), spectrum.to_vec())?;
    let seed = [1, -2, 3, -4, 5].map(Q::from_integer);
    let scaled = seed.each_ref().map(|x| x / Q::from_integer(-3));
    for k in 1..=5 {
        let coarse = checked(&a, &seed, k, 3)?;
        let fine = checked(&a, &scaled, k, 14)?;
        assert_eq!(fine, a.lanczos(&seed, k, 14)?);
        assert_eq!(fine.steps(), k);
        assert_eq!(fine.stop == LanczosStop::InvariantSubspace, k == 5);
        for (i, (c, e)) in coarse.estimates.iter().zip(&fine.estimates).enumerate() {
            assert!(c.lower <= e.lower && e.lower <= e.upper && e.upper <= c.upper);
            assert!(e.residual_squared_upper <= c.residual_squared_upper);
            let mid = e.midpoint();
            assert!(
                spectrum
                    .iter()
                    .any(|x| square(&(x - &mid)) <= e.residual_squared_upper)
            );
            if k == 5 {
                assert!(e.lower <= spectrum[i] && spectrum[i] <= e.upper);
            }
        }
    }
    Ok(())
}

#[test]
fn invalid_seeds_shapes_and_limits() -> Test {
    use SparseSolveError::{Asymmetric, LanczosLimit, NonSquare, Storage, ZeroSeed};
    let empty = CsrMatrix::new(0, 0, vec![0], vec![], vec![])?;
    assert_eq!(empty.lanczos(&[], 1, 0), Err(ZeroSeed));
    let wide = CsrMatrix::new(1, 2, vec![0, 0], vec![], vec![])?;
    assert_eq!(
        wide.lanczos(&[Q::ONE], 1, 0),
        Err(NonSquare {
            rows: 1,
            columns: 2
        })
    );
    let seed = [Q::ONE, Q::ZERO];
    let bad = CsrMatrix::new(2, 2, vec![0, 1, 1], vec![1], vec![Q::ONE])?;
    assert_eq!(
        bad.lanczos(&seed, 1, 0),
        Err(Asymmetric { row: 0, column: 1 })
    );
    assert_eq!(
        bad.into_csc()?.lanczos(&seed, 1, 0),
        Err(Asymmetric { row: 0, column: 1 })
    );
    let a = CsrMatrix::new(2, 2, vec![0, 1, 1], vec![1], vec![Q::ZERO])?;
    assert_eq!(a.lanczos(&[Q::ZERO, Q::ZERO], 2, 1), Err(ZeroSeed));
    assert_eq!(
        a.lanczos(&[], 1, 1),
        Err(Storage(SparseError::Length {
            expected: 2,
            actual: 0
        }))
    );
    assert_eq!(a.lanczos(&seed, 0, 0), Err(LanczosLimit));
    assert_eq!(
        checked(&a, &seed, 65, 129)?.stop,
        LanczosStop::InvariantSubspace
    );
    let tridiag = CsrMatrix::new(
        2,
        2,
        vec![0, 2, 4],
        vec![0, 1, 0, 1],
        vec![Q::from_integer(2), Q::ONE, Q::ONE, Q::from_integer(3)],
    )?;
    let bisected = checked(&tridiag, &[Q::ONE, Q::ZERO], 65, 129)?;
    assert_eq!(bisected.estimates.len(), 2);
    assert!(bisected.estimates[0].upper >= bisected.estimates[0].lower);
    let required = 9 * size_of::<Q>() + 2 * size_of::<RitzEstimate>();
    let limit = required - 1;
    assert_eq!(
        a.lanczos_with_limit(&seed, 64, 128, limit),
        Err(Storage(SparseError::Limit { required, limit }))
    );
    let zero = checked(&a, &seed, 64, 128)?;
    assert_eq!(a.lanczos_with_limit(&seed, 64, 128, required)?, zero);
    assert_eq!(zero.diagonal, [Q::ZERO]);
    assert_eq!(zero.stop, LanczosStop::InvariantSubspace);
    Ok(())
}
