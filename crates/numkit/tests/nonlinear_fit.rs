//! Damped nonlinear least squares, including rank defects and a noisy fit.
#![cfg(feature = "solve")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    fitting::{Evaluation, Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn decay(c: &mut Context, [a, b]: &[D; 2]) -> Result<Evaluation<2, 6>, ConversionError> {
    let mut power = D::ONE;
    let mut derivative = D::ZERO;
    let mut rows = [const { [const { D::ZERO }; 2] }; 6];
    let mut residual = [const { D::ZERO }; 6];
    for ((row, r), y) in rows
        .iter_mut()
        .zip(&mut residual)
        .zip([250, 155, 89, 58, 33, 23])
    {
        *r = c.fma(a, &power, &D::new(-y, 2));
        *row = [power.clone(), c.mul(a, &derivative)];
        derivative = c.fma(b, &derivative, &power);
        power = c.mul(b, &power);
    }
    Ok((residual, rows))
}

#[test]
fn noisy_fit_with_eliminated_parameter_reference() -> Test {
    let options = Options {
        precision: 68,
        gradient_tolerance: D::new(1, 26),
        ..Options::default()
    };
    let expected: Vec<D> = include_str!("nonlinear_fit.txt")
        .split_whitespace()
        .map(str::parse)
        .collect::<Result<_, _>>()?;
    let mut calls = 0;
    let r = options.levenberg_marquardt([D::ONE, D::new(3, 1)], |c, x| {
        calls += 1;
        assert_eq!(c.precision(), options.precision);
        assert_eq!(c.rounding, Rounding::HalfEven);
        assert_eq!(c.status(), Status::EMPTY);
        let result = decay(c, x)?;
        c.raise(Status::INVALID_OPERATION);
        c.rounding = Rounding::Floor;
        Ok(result)
    })?;
    eprintln!(
        "Noisy fit {} steps, {} evaluations, sum of squares {}",
        r.iterations, r.evaluations, r.sum_squares
    );
    assert_eq!(r.stop, Stop::Tolerance, "{r:?}");
    assert_eq!(r.evaluations, calls);
    assert!(r.trials <= u64::from(r.iterations) * u64::from(options.max_trials));
    assert_eq!(expected.len(), 9);
    for (actual, reference) in r
        .point
        .iter()
        .chain([&r.sum_squares])
        .chain(&r.residual)
        .zip(&expected)
    {
        assert!(
            (actual - reference).abs() < D::new(1, 24),
            "got {actual}, expected {reference}"
        );
    }
    assert!(
        r.gradient
            .iter()
            .all(|g| g.abs() <= options.gradient_tolerance)
    );
    let mut c = Context::new(options.precision)?;
    assert_eq!(r.residual, decay(&mut c, &r.point)?.0);
    Ok(())
}

fn bowl(c: &mut Context, [x, y]: &[D; 2]) -> Result<Evaluation<2, 2>, ConversionError> {
    let gap = c.fma(&(-x), x, y);
    Ok((
        [c.sub(&D::ONE, x), c.mul(&D::from(10), &gap)],
        [[-D::ONE, D::ZERO], [c.mul(&D::from(-20), x), D::from(10)]],
    ))
}

#[test]
fn rosenbrock_and_rejections() -> Test {
    let options = Options {
        precision: 50,
        gradient_tolerance: D::new(1, 20),
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::new(-12, 1), D::ONE], bowl)?;
    eprintln!(
        "Rosenbrock {} steps, {} trials, sum of squares {}",
        r.iterations, r.trials, r.sum_squares
    );
    assert!(
        matches!(r.stop, Stop::Zero | Stop::Tolerance | Stop::Stationary),
        "{r:?}"
    );
    assert!(r.trials > u64::from(r.iterations));
    assert!(r.evaluations <= 1 + r.trials);
    assert!(r.point.iter().all(|a| (a - D::ONE).abs() < D::new(1, 17)));
    assert!(r.sum_squares < D::new(1, 34));
    Ok(())
}

#[test]
fn one_augmented_step() -> Test {
    // r = (x − 1, x + y − 3, 2y − 2). At the origin with λ=1
    // the exact damped system is [[3,1],[1,6]] d = [4,7].
    let options = Options {
        precision: 48,
        max_iterations: 1,
        initial_damping: D::ONE,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::ZERO, D::ZERO], |c, [x, y]| {
        let s = c.add(x, y);
        Ok((
            [
                c.sub(x, &D::ONE),
                c.sub(&s, &D::from(3)),
                c.fma(&D::from(2), y, &D::from(-2)),
            ],
            [[D::ONE, D::ZERO], [D::ONE, D::ONE], [D::ZERO, D::from(2)]],
        ))
    })?;
    assert_eq!(r.stop, Stop::Limit);
    assert_eq!(r.trials, 1);
    assert_eq!(r.iterations, 1);
    assert_eq!(r.damping, D::ONE);
    assert_eq!(r.evaluations, 2);
    assert!(r.point.iter().all(|v| (v - D::ONE).abs() < D::new(1, 45)));
    Ok(())
}

#[test]
fn dependent_columns_and_stationary_residuals() -> Test {
    // One equation in two unknowns. The two coordinate updates agree.
    let r = Options::default().levenberg_marquardt([D::from(2), D::ZERO], |c, [x, y]| {
        let sum = c.add(x, y);
        Ok(([c.sub(&sum, &D::from(4))], [[D::ONE, D::ONE]]))
    })?;
    assert!(matches!(r.stop, Stop::Tolerance | Stop::Zero), "{r:?}");
    for (x, target) in r.point.iter().zip([3, 1]) {
        assert!((x - D::from(target)).abs() < D::new(1, 11));
    }
    // A zero Jacobian may cause stationarity far from a fit.
    let r = Options::default()
        .levenberg_marquardt([D::ZERO], |_, _| Ok(([D::from(9)], [[D::ZERO]])))?;
    assert_eq!(r.stop, Stop::Stationary);
    assert_eq!(r.sum_squares, D::from(81));
    assert_eq!(r.trials, 0);
    let r = Options::default().levenberg_marquardt([D::ONE, D::ONE], bowl)?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.iterations, 0);
    assert_eq!(r.evaluations, 1);
    Ok(())
}

#[test]
fn compare_reductions_before_cost_rounding() -> Test {
    // Both rounded costs equal 10^70. The variable part still improves.
    let options = Options {
        max_iterations: 1,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::ONE], |_, [x]| {
        Ok(([D::new(1, -35), x.clone()], [[D::ZERO], [D::ONE]]))
    })?;
    assert_eq!(r.iterations, 1);
    assert_eq!(r.sum_squares, D::new(1, -70));
    assert!(r.point[0].abs() < D::new(1, 3));
    Ok(())
}

#[test]
fn budgets_nonfinite_trials_and_resolution() -> Test {
    let options = Options {
        max_trials: 1,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::new(1, 1)], |c, [x]| {
        Ok(([c.fma(x, x, &(-D::ONE))], [[c.add(x, x)]]))
    })?;
    assert_eq!(r.stop, Stop::NoDecrease);
    assert_eq!(r.iterations, 0);
    assert_eq!(r.point, [D::new(1, 1)]);
    assert_eq!(r.residual, [D::new(-99, 2)]);
    assert_eq!(r.evaluations, 2);
    let options = Options {
        max_iterations: 1,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::ZERO], |c, [x]| {
        if *x > D::new(75, 2) {
            return Ok(([D::NAN], [[D::NAN]]));
        }
        Ok(([c.sub(x, &D::ONE)], [[D::ONE]]))
    })?;
    assert_eq!(r.stop, Stop::Limit);
    assert!(r.damping > options.initial_damping);
    assert!(r.trials > 1);
    assert_eq!(r.evaluations, r.trials + 1);
    let options = Options {
        precision: 3,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::new(1, -10)], |_, _| Ok(([D::ONE], [[D::ONE]])))?;
    assert_eq!(r.stop, Stop::Resolution);
    assert_eq!(r.evaluations, 1);
    assert_eq!(r.trials, 1);
    let options = Options {
        max_iterations: 0,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::ONE, D::ZERO], bowl)?;
    assert_eq!(r.stop, Stop::Limit);
    assert_eq!(r.evaluations, 1);
    assert_eq!(r.trials, 0);
    Ok(())
}

#[test]
fn validation_and_callback_errors() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let o = Options::default();
    assert_eq!(
        o.levenberg_marquardt::<0, 1>([], |_, _| Err(Range)),
        Err(Invalid)
    );
    assert_eq!(
        o.levenberg_marquardt::<1, 0>([D::ZERO], |_, _| Err(Range)),
        Err(Invalid)
    );
    for bad in [
        Options {
            precision: 0,
            ..o.clone()
        },
        Options {
            precision: Context::MAX_PRECISION + 1,
            ..o.clone()
        },
        Options {
            max_trials: 0,
            ..o.clone()
        },
    ] {
        assert_eq!(bad.levenberg_marquardt([D::ONE, D::ONE], bowl), Err(Range));
    }
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        Options {
            precision: Context::MAX_PRECISION,
            ..o.clone()
        }
        .levenberg_marquardt([D::ONE, D::ONE], bowl),
        Err(Range)
    );
    for bad in [
        Options {
            initial_damping: D::ZERO,
            ..o.clone()
        },
        Options {
            gradient_tolerance: -D::ONE,
            ..o.clone()
        },
    ] {
        assert_eq!(
            bad.levenberg_marquardt([D::ONE, D::ONE], bowl),
            Err(Invalid)
        );
    }
    assert_eq!(
        o.levenberg_marquardt([D::NAN, D::ONE], bowl),
        Err(NonFinite)
    );
    assert_eq!(
        o.levenberg_marquardt([D::ONE], |_, _| Ok(([D::ZERO], [[D::INFINITY]]))),
        Err(NonFinite)
    );
    let mut calls = 0;
    let r = o.levenberg_marquardt([D::ZERO], |_, _| {
        calls += 1;
        if calls > 1 {
            return Err(ConversionError::DivisionByZero);
        }
        Ok(([D::ONE], [[D::ONE]]))
    });
    assert_eq!(r, Err(ConversionError::DivisionByZero));
    assert_eq!(calls, 2);
    Ok(())
}

#[test]
fn weak_direction_survives_triangularization() -> Test {
    // The normal equations at 44 digits would lose the 10^-50 determinant.
    let options = Options {
        precision: 44,
        initial_damping: D::new(1, 75),
        gradient_tolerance: D::ZERO,
        max_iterations: 1,
        ..Options::default()
    };
    let r = options.levenberg_marquardt([D::ZERO, D::ZERO], |c, [x, y]| {
        let e = D::new(1, 25);
        let sum = c.add(x, y);
        let offset = c.add(y, &D::ONE);
        let second = c.fma(&offset, &e, &sum);
        Ok((
            [sum, second],
            [[D::ONE, D::ONE], [D::ONE, c.add(&D::ONE, &e)]],
        ))
    })?;
    assert_eq!(r.iterations, 1);
    assert!((&r.point[0] - D::ONE).abs() < D::new(1, 20), "{r:?}");
    assert!((&r.point[1] + D::ONE).abs() < D::new(1, 20));
    Ok(())
}

#[test]
fn maximum_dimensions() -> Test {
    let o = Options {
        max_iterations: 1,
        ..Options::default()
    };
    let r = o.levenberg_marquardt([const { D::ONE }; 16], |_, x| {
        let residual = core::array::from_fn::<_, 32, _>(|i| x[i % 16].clone());
        let jacobian = core::array::from_fn(|i| {
            core::array::from_fn(|j| if j == i % 16 { D::ONE } else { D::ZERO })
        });
        Ok((residual, jacobian))
    })?;
    assert_eq!(r.iterations, 1);
    assert_eq!(r.evaluations, 2);
    assert!(r.sum_squares < D::new(1, 4));
    Ok(())
}

#[test]
fn accepts_dimensions_and_budgets_past_former_limits() -> Test {
    // 20 parameters (> 16), 40 residuals (> 32), max_trials > 64.
    let o = Options {
        max_trials: 80,
        max_iterations: 8,
        gradient_tolerance: D::new(1, 18),
        ..Options::default()
    };
    let r = o.levenberg_marquardt([const { D::ONE }; 20], |cx, x| {
        let residual = core::array::from_fn::<_, 40, _>(|i| cx.sub(&x[i % 20], &D::from(i % 20)));
        let jacobian = core::array::from_fn(|i| {
            core::array::from_fn(|j| if j == i % 20 { D::ONE } else { D::ZERO })
        });
        Ok((residual, jacobian))
    })?;
    assert!(
        matches!(r.stop, Stop::Zero | Stop::Tolerance | Stop::Stationary),
        "{r:?}"
    );
    for (j, value) in r.point.iter().enumerate() {
        assert!((value - D::from(j)).abs() < D::new(1, 16));
    }

    // Precision > 4,096 on exact 1D linear residual x - 2.
    let high = Options {
        precision: 4100,
        max_trials: 80,
        initial_damping: D::new(1, 100),
        gradient_tolerance: D::new(1, 20),
        max_iterations: 4,
    };
    let r = high.levenberg_marquardt([D::ZERO], |cx, [x]| {
        Ok(([cx.sub(x, &D::from(2))], [[D::ONE]]))
    })?;
    assert!(matches!(r.stop, Stop::Zero | Stop::Tolerance), "{r:?}");
    assert!((&r.point[0] - D::from(2)).abs() < D::new(1, 19));
    Ok(())
}
