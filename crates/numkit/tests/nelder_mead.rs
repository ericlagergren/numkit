//! Local optima, classical simplex trials, exhaustion and input validation.
#![cfg(feature = "alloc")]

use numkit::{ConversionError, Decimal as D, SimplexStop, Status};

type Test = Result<(), ConversionError>;

#[test]
fn coupled_quadratic_in_three_coordinates() -> Test {
    let start = [8, -2, 1].map(D::from);
    let steps = [-1, 2, 3].map(D::from);
    let result = D::nelder_mead(
        &start,
        &steps,
        48,
        &D::new(1, 20),
        &D::new(1, 40),
        1200,
        |cx, x| {
            let [x, y, z] = x else {
                return Err(ConversionError::Invalid);
            };
            let a = cx.add(x, y);
            let a = cx.sub(&a, &D::from(3));
            let b = cx.sub(y, z);
            let b = cx.sub(&b, &D::from(5));
            let c = cx.add(z, &D::from(3));
            let ab = cx.mul_add_mul(&a, &a, &b, &b);
            Ok(cx.mul_add_mul(&c, &c, &ab, &D::ONE))
        },
    )?;
    assert_eq!(result.stop, SimplexStop::Tolerance);
    for (actual, exact) in result.estimate.iter().zip([1, 2, -3]) {
        assert!((actual - D::from(exact)).abs() < D::new(1, 18));
    }
    assert!(result.value < D::new(1, 38));
    Ok(())
}

#[test]
fn rosenbrock_valley() -> Test {
    let start = [D::new(-12, 1), D::ONE];
    let step = [D::new(-6, 2), D::new(5, 2)];
    let best = D::nelder_mead(
        &start,
        &step,
        40,
        &D::new(1, 12),
        &D::new(1, 24),
        1000,
        |cx, v| {
            let [x, y] = v else {
                return Err(ConversionError::Invalid);
            };
            let a = cx.sub(&D::ONE, x);
            let square = cx.mul(x, x);
            let b = cx.sub(y, &square);
            let c = cx.mul(&b, &D::from(10));
            Ok(cx.mul_add_mul(&a, &a, &c, &c))
        },
    )?;
    assert_eq!(best.stop, SimplexStop::Tolerance);
    assert!(best.value < D::new(1, 21));
    for x in best.estimate {
        assert!((x - D::ONE).abs() < D::new(1, 10));
    }
    Ok(())
}

#[test]
fn exact_trials_and_budget_during_expansion() -> Test {
    let d = D::ZERO;
    for budget in 2..=4 {
        let mut seen = Vec::new();
        let result = D::nelder_mead(&[D::ONE], &[D::ONE], 30, &d, &d, budget, |cx, x| {
            let [x] = x else {
                return Err(ConversionError::Invalid);
            };
            assert_eq!(cx.precision(), 30);
            assert_eq!(cx.status(), Status::EMPTY);
            let _ = cx.div(&D::ONE, &D::from(3));
            seen.push(x.clone());
            Ok(-x)
        })?;
        assert_eq!(seen, (1..=budget).map(D::from).collect::<Vec<_>>());
        assert_eq!(result.evaluations, budget);
        assert_eq!(result.stop, SimplexStop::Limit);
        assert_eq!(result.estimate, [D::from(budget)]);
        assert_eq!(result.value, -D::from(budget));
    }
    Ok(())
}

#[test]
fn exact_shrink_and_first_tie() -> Test {
    let mut seen = Vec::new();
    let initial = [D::ZERO, D::ZERO];
    // With a flat objective, reflect, contract inside, then shrink.
    let result = D::nelder_mead(
        &initial,
        &[D::from(4), D::from(8)],
        20,
        &D::ZERO,
        &D::ZERO,
        6,
        |_, p| {
            seen.push(p.to_vec());
            Ok(D::ONE)
        },
    )?;
    let path = [[0, 0], [4, 0], [0, 8], [4, -8], [1, 4], [2, 0]].map(|p| p.map(D::from).to_vec());
    assert_eq!(seen, path);
    assert_eq!(result.stop, SimplexStop::Limit);
    assert_eq!(result.estimate, initial);
    assert_eq!(result.evaluations, 6);
    let stopped = D::nelder_mead(&[D::ONE], &[D::ONE], 1, &D::ZERO, &D::ZERO, 50, |_, _| {
        Ok(D::ONE)
    })?;
    assert_eq!(stopped.stop, SimplexStop::Resolution);
    Ok(())
}

#[test]
fn tolerance_requires_both_spreads() -> Test {
    for (x, f, stop) in [
        (0, 10, SimplexStop::Limit),
        (1, 0, SimplexStop::Limit),
        (1, 10, SimplexStop::Tolerance),
    ] {
        let r = D::nelder_mead(
            &[D::ONE],
            &[D::ONE],
            10,
            &D::from(x),
            &D::from(f),
            2,
            |_, p| p.first().cloned().ok_or(ConversionError::Invalid),
        )?;
        assert_eq!(r.stop, stop);
    }
    Ok(())
}

#[test]
fn invalid_configuration_and_callback_failures() {
    let run = |start: &[D], step: &[D], precision, budget, tol: &D| {
        D::nelder_mead(start, step, precision, tol, &D::ZERO, budget, |_, _| {
            panic!("unexpected probe")
        })
    };
    let one = [D::ONE];
    let zero = &D::ZERO;
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(run(&[], &[], 10, 5, zero), invalid);
    assert_eq!(run(&one, &[], 10, 5, zero), invalid);
    assert_eq!(run(&one, &one, 10, 1, zero), invalid);
    assert_eq!(run(&one, &[D::ZERO], 10, 5, zero), invalid);
    assert_eq!(run(&one, &[D::new(1, 10)], 3, 5, zero), invalid);
    assert_eq!(run(&one, &one, 10, 5, &-D::ONE), invalid);
    assert_eq!(run(&one, &one, 0, 5, zero), Err(ConversionError::Range));
    assert_eq!(
        run(&one, &[D::NAN], 10, 5, zero),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        D::nelder_mead(&one, &one, 10, zero, zero, 5, |_, _| Ok(D::NAN)),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        D::nelder_mead(&one, &one, 10, zero, zero, 5, |_, _| Err(
            ConversionError::Inexact
        )),
        Err(ConversionError::Inexact)
    );
}

/// First 15 probes from scipy.optimize.minimize 1.17.0, Nelder-Mead with
/// adaptive=False, zero tolerances, maxfev=15 and the first three points
/// as initial_simplex. Scaling by 4096 makes all coordinates exact integers.
#[test]
fn scipy_trial_sequence() -> Test {
    let expected = [
        [0, 0],
        [20480, 0],
        [0, 32768],
        [20480, -32768],
        [5120, 16384],
        [-15360, 16384],
        [11520, 4096],
        [16640, 20480],
        [4160, 5120],
        [10560, -7168],
        [6480, 10496],
        [-880, 11520],
        [2220, 9664],
        [4540, 15040],
        [4255, 7600],
    ];
    let mut path = Vec::new();
    let start = [D::ZERO, D::ZERO];
    let steps = [D::from(5), D::from(8)];
    let best = D::nelder_mead(&start, &steps, 38, &D::ZERO, &D::ZERO, 15, |cx, p| {
        let [a, b] = p else {
            return Err(ConversionError::Invalid);
        };
        let scale = D::from(4096);
        path.push([cx.mul(a, &scale), cx.mul(b, &scale)]);
        let x = cx.sub(a, &D::ONE);
        let y = cx.sub(b, &D::from(2));
        let triple = cx.mul(&y, &D::from(3));
        Ok(cx.mul_add_mul(&x, &x, &triple, &y))
    })?;
    assert_eq!(path, expected.map(|row| row.map(D::from)));
    assert_eq!(best.evaluations, 15);
    assert_eq!(best.stop, SimplexStop::Limit);
    Ok(())
}
