//! Stability, local estimates and limits for linearly implicit integration.
#![cfg(feature = "solve")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    ode::{Options, Stop, solve_stiff},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn controls() -> Options {
    Options {
        precision: 36,
        initial_step: D::ONE,
        absolute_tolerance: D::new(1, 3),
        relative_tolerance: D::ZERO,
        max_attempts: 1000,
    }
}

#[test]
fn stiff_decay_matches_stability_function() -> Test {
    for lambda in [-1_000, -1_000_000, -1_000_000_000] {
        let options = Options {
            max_attempts: 1,
            ..controls()
        };
        let answer = solve_stiff(
            D::ZERO,
            D::ONE,
            &[D::ONE],
            &options,
            |cx, _, [y], [f], [[jac]]| {
                *jac = D::from(lambda);
                *f = cx.mul(jac, y);
                Ok(())
            },
        )?;
        assert_eq!(answer.stop, Stop::Reached);
        assert_eq!(
            (answer.accepted, answer.rejected, answer.evaluations),
            (1, 0, 3)
        );
        // Two half steps give 1/(1-λ/2)^2. All exact solutions here
        // are smaller than exp(-1000) < 10^-400.
        let mut reference = Context::new(64)?;
        let denominator = (1 - i64::from(lambda) / 2).pow(2);
        let expected = reference.div(&D::ONE, &D::from(denominator));
        let coarse = reference.div(&D::ONE, &D::from(1 - lambda));
        assert!((&answer.state[0] - &expected).abs() < D::new(1, 30));
        let trial = answer.last.ok_or("missing estimate")?;
        assert!((&trial.errors[0] - (coarse - expected)).abs() < D::new(1, 30));
        assert!(trial.ratio < D::ONE);
    }
    Ok(())
}

#[test]
fn forced_solution_at_moving_equilibrium() -> Test {
    // y' = 1 + 10^6(t-y), exact solution y=t. Sampling f at the start
    // time instead of the end time misses the forcing almost entirely.
    let options = Options {
        initial_step: D::new(3, 1),
        ..controls()
    };
    for (start, end) in [(0, 1), (1, 0)] {
        let mut times = Vec::new();
        let result = solve_stiff(
            D::from(start),
            D::from(end),
            &[D::from(start)],
            &options,
            |cx, t, [y], [f], [[jac]]| {
                assert_eq!(cx.status(), Status::EMPTY);
                assert_eq!(cx.rounding, Rounding::HalfEven);
                times.push(t.clone());
                *jac = D::from(-1_000_000);
                *f = cx.fma(jac, &(y - t), &D::ONE);
                cx.rounding = Rounding::Floor;
                cx.raise(Status::INEXACT);
                Ok(())
            },
        )?;
        assert_eq!(result.stop, Stop::Reached);
        assert_eq!(result.time, D::from(end));
        assert_eq!(result.state, [D::from(end)]);
        assert_eq!(
            (result.accepted, result.rejected, result.evaluations),
            (3, 0, 9)
        );
        let last = result.last.ok_or("missing final trial")?;
        assert_eq!(last.errors, [D::ZERO]);
        assert_eq!(last.step, D::new(i128::from(end - start), 1));
        let t = if start == 0 { 30 } else { 70 };
        let mid = if start == 0 { 15 } else { 85 };
        assert_eq!(times[..3], [D::new(t, 2), D::new(mid, 2), D::new(t, 2)]);
    }
    Ok(())
}

#[test]
fn row_exchange_and_stationary_component() -> Test {
    // A = [[1,1],[-2,-4]]. I-A starts with a zero diagonal.
    // (I-A/2)^-1 = [[3/2,1/4],[-1/2,1/4]].
    let options = Options {
        absolute_tolerance: D::new(4, 1),
        max_attempts: 1,
        ..controls()
    };
    let r = solve_stiff(
        D::ZERO,
        D::ONE,
        &[D::ONE, D::ZERO, D::from(7)],
        &options,
        |_, _, [x, y, _], [a, b, c], jac| {
            *a = x + y;
            *b = D::from(-2) * x - D::from(4) * y;
            *c = D::ZERO;
            *jac = [
                [D::ONE, D::ONE, D::ZERO],
                [D::from(-2), D::from(-4), D::ZERO],
                [D::ZERO, D::ZERO, D::ZERO],
            ];
            Ok(())
        },
    )?;
    assert_eq!(r.stop, Stop::Reached);
    assert_eq!(r.state, [D::new(2125, 3), D::new(-875, 3), D::from(7)]);
    assert_eq!(
        r.last.ok_or("missing estimate")?.errors,
        [D::new(375, 3), D::new(125, 3), D::ZERO]
    );
    Ok(())
}

#[test]
fn rejection_halving_and_budget() -> Test {
    // y'=t gives a full step of 1, two half steps total 3/4 and
    // estimated error 1/4. At width 1/2 the estimate drops to 1/16.
    for attempts in 0..=3 {
        let options = Options {
            absolute_tolerance: D::new(1, 1),
            max_attempts: attempts,
            ..controls()
        };
        let r = solve_stiff(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &options,
            |_, t, _, [f], [[jac]]| {
                *f = t.clone();
                *jac = D::ZERO;
                Ok(())
            },
        )?;
        assert_eq!(
            r.stop,
            if attempts == 3 {
                Stop::Reached
            } else {
                Stop::Limit
            }
        );
        assert_eq!(r.rejected, attempts.min(1));
        assert_eq!(r.evaluations, 3 * attempts);
        assert_eq!(
            r.time,
            D::new(i128::from(attempts.saturating_sub(1)) * 5, 1)
        );
        if attempts == 0 {
            assert!(r.last.is_none());
        } else {
            let trial = r.last.ok_or("missing estimate")?;
            let error = if attempts == 1 {
                D::new(25, 2)
            } else {
                D::new(625, 4)
            };
            assert_eq!(trial.ratio, &error * D::from(10));
            assert_eq!(trial.errors, [error]);
        }
        if attempts <= 1 {
            assert_eq!(r.state, [D::ZERO]);
        }
        if attempts == 3 {
            assert_eq!(r.state, [D::new(625, 3)]);
        }
    }
    Ok(())
}

#[test]
fn zero_pivot_retries_and_clears_diagnostics() -> Test {
    // For y'=y, a full step of 1 is singular. A half step resolves it.
    for (width, end, limit, calls, accepted) in
        [(10, 10, 1, 1, 0), (10, 10, 3, 7, 2), (5, 15, 2, 4, 1)]
    {
        let options = Options {
            initial_step: D::new(width, 1),
            absolute_tolerance: D::from(10),
            max_attempts: limit,
            ..controls()
        };
        let r = solve_stiff(
            D::ZERO,
            D::new(end, 1),
            &[D::ONE],
            &options,
            |_, _, [y], [f], [[jac]]| {
                *f = y.clone();
                *jac = D::ONE;
                Ok(())
            },
        )?;
        assert_eq!(
            (r.evaluations, r.accepted, r.rejected),
            (calls, accepted, 1)
        );
        assert_eq!(r.time, D::new(5 * i128::from(accepted), 1));
        if accepted < 2 {
            assert_eq!(r.stop, Stop::Limit);
            assert!(r.last.is_none());
        } else {
            assert_eq!(r.stop, Stop::Reached);
            assert!(r.last.is_some());
        }
    }
    // A singular second half discards the already advanced midpoint.
    let options = Options {
        max_attempts: 1,
        ..controls()
    };
    let r = solve_stiff(
        D::ZERO,
        D::ONE,
        &[D::ONE],
        &options,
        |cx, t, [y], [f], [[jac]]| {
            *jac = cx.mul(&D::from(2), t);
            *f = cx.mul(jac, y);
            Ok(())
        },
    )?;
    assert_eq!((r.stop, r.evaluations), (Stop::Limit, 3));
    assert_eq!(r.state, [D::ONE]);
    assert_eq!(r.time, D::ZERO);
    assert!(r.last.is_none());
    Ok(())
}

#[test]
fn nonlinear_convergence() -> Test {
    // y'=-y² has y(1)=1/2. Tightening the local tolerance should
    // improve the approximation without promising a global bound.
    let mut previous = D::ONE;
    for scale in [2, 3, 4, 5] {
        let options = Options {
            absolute_tolerance: D::new(1, scale),
            ..controls()
        };
        let r = solve_stiff(
            D::ZERO,
            D::ONE,
            &[D::ONE],
            &options,
            |cx, _, [y], [f], [[jac]]| {
                *f = -cx.mul(y, y);
                *jac = -cx.add(y, y);
                Ok(())
            },
        )?;
        assert_eq!(r.stop, Stop::Reached);
        assert_eq!(r.evaluations, 3 * (r.accepted + r.rejected));
        let error = (&r.state[0] - D::new(5, 1)).abs();
        assert!(error < previous);
        previous = error;
    }
    assert!(previous < D::new(1, 2));
    Ok(())
}

#[test]
fn state_or_time_resolution() -> Test {
    let options = Options {
        precision: 5,
        ..controls()
    };
    let huge: D = "1e30".parse()?;
    let r = solve_stiff(
        huge.clone(),
        &huge + D::ONE,
        &[D::ONE],
        &options,
        |_, _, _, _, _| unreachable!(),
    )?;
    assert_eq!((r.stop, r.evaluations), (Stop::Resolution, 0));
    let r = solve_stiff(
        D::ZERO,
        D::ONE,
        core::array::from_ref(&huge),
        &options,
        |_, _, _, [f], [[jac]]| {
            *f = D::ONE;
            *jac = D::ZERO;
            Ok(())
        },
    )?;
    assert_eq!(
        (r.stop, r.evaluations, r.rejected),
        (Stop::Resolution, 3, 1)
    );
    assert_eq!(r.state, [huge]);
    Ok(())
}

#[test]
fn callback_validation_and_failures() -> Test {
    for (mode, error) in [
        (0, ConversionError::NonFinite),
        (1, ConversionError::NonFinite),
        (2, ConversionError::Range),
        (3, ConversionError::Inexact),
    ] {
        let result = solve_stiff(
            D::ZERO,
            D::ONE,
            &[D::ONE],
            &controls(),
            |cx, _, _, [f], [[jac]]| {
                if mode != 0 {
                    *f = D::ONE;
                }
                if mode != 1 {
                    *jac = D::ZERO;
                }
                if mode == 2 {
                    cx.raise(Status::UNDERFLOW);
                }
                if mode == 3 {
                    return Err(ConversionError::Inexact);
                }
                Ok(())
            },
        );
        assert_eq!(result, Err(error));
    }
    Ok(())
}

#[test]
fn preflight_without_large_stack_frame() -> Test {
    let initial = vec![D::ZERO; 512];
    let large: &[D; 512] = initial.as_slice().try_into()?;
    let budget_zero = Options {
        max_attempts: 0,
        ..controls()
    };
    let large_stop = solve_stiff(
        D::ZERO,
        D::ONE,
        large,
        &budget_zero,
        |_, _, _, _, _| unreachable!(),
    )?;
    assert_eq!((large_stop.stop, large_stop.evaluations), (Stop::Limit, 0));
    assert_eq!(
        solve_stiff(
            D::ZERO,
            D::ONE,
            &[],
            &controls(),
            |_, _, _, _, _| unreachable!()
        ),
        Err(ConversionError::Invalid)
    );
    let mut o = controls();
    let check = |options: &Options| {
        solve_stiff(
            D::ZERO,
            D::ONE,
            &[D::ONE],
            options,
            |_, _, _, _, _| unreachable!(),
        )
    };
    o.max_attempts = u32::MAX;
    let short = solve_stiff(D::ZERO, D::ONE, &[D::ONE], &o, |_, _, _, [f], [[jac]]| {
        *f = D::ZERO;
        *jac = D::ZERO;
        Ok(())
    })?;
    assert_eq!((short.stop, short.evaluations), (Stop::Reached, 3));
    o.max_attempts = 0;
    assert_eq!(check(&o)?.stop, Stop::Limit);
    o.precision = Context::MAX_PRECISION + 1;
    assert_eq!(check(&o), Err(ConversionError::Range));
    #[cfg(target_pointer_width = "64")]
    {
        o.precision = Context::MAX_PRECISION;
        assert_eq!(check(&o), Err(ConversionError::Range));
    }
    let reached = solve_stiff(
        D::ONE,
        D::ONE,
        &[D::ONE],
        &controls(),
        |_, _, _, _, _| unreachable!(),
    )?;
    assert_eq!((reached.stop, reached.evaluations), (Stop::Reached, 0));
    Ok(())
}

#[test]
fn dense_limit_and_component_scale() -> Test {
    // At three digits the active component's ratio is rounded up from
    // (1/4)/(0.15 + 0.1×0.75) = 10/9. A global scale would accept.
    let mut state = [const { D::ZERO }; Options::MAX_STIFF_COMPONENTS];
    state[0] = D::from(1000);
    let options = Options {
        precision: 3,
        relative_tolerance: D::new(1, 1),
        absolute_tolerance: D::new(15, 2),
        max_attempts: 1,
        ..controls()
    };
    let r = solve_stiff(D::ZERO, D::ONE, &state, &options, |_, t, _, f, jac| {
        f.fill(D::ZERO);
        f[1] = t.clone();
        for row in jac {
            row.fill(D::ZERO);
        }
        Ok(())
    })?;
    assert_eq!((r.stop, r.rejected), (Stop::Limit, 1));
    assert_eq!(r.state, state);
    assert_eq!(r.last.ok_or("missing ratio")?.ratio, D::new(112, 2));
    Ok(())
}

#[test]
fn beyond_old_dimension_and_precision_limits() -> Test {
    // 20-component (> 16) coupled stiff system with exact moving equilibrium y_i(t) = t:
    // f_i(t, y) = 1 - 1000 (y_i - t) + (y_{(i+1)%20} - t).
    const N: usize = 20;
    let initial = [const { D::ZERO }; N];
    let opts = Options {
        initial_step: D::ONE,
        absolute_tolerance: D::new(1, 6),
        ..controls()
    };
    let r = solve_stiff(D::ZERO, D::ONE, &initial, &opts, |cx, t, y, f, jac| {
        for (i, row) in jac.iter_mut().enumerate() {
            row.fill(D::ZERO);
            row[i] = D::from(-1000);
            let next = (i + 1) % N;
            row[next] = D::ONE;
            let diff_i = cx.sub(&y[i], t);
            let diff_next = cx.sub(&y[next], t);
            let term = cx.fma(&D::from(-1000), &diff_i, &diff_next);
            f[i] = cx.add(&D::ONE, &term);
        }
        Ok(())
    })?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state.len(), N);
    for y in &r.state {
        assert!((y - D::ONE).abs() < D::new(1, 28), "{y}");
    }

    // 4,200 significant digits (> 4,096): y' = -4 y, y(0) = 1 on [0, 1] in 1 step.
    // Two half steps of h=1/2 give exact 1/(1 + 2)^2 = 1/9 to 4,200 digits.
    let hi_opts = Options {
        precision: 4200,
        initial_step: D::ONE,
        absolute_tolerance: D::ONE,
        relative_tolerance: D::ZERO,
        max_attempts: 1,
    };
    let r = solve_stiff(
        D::ZERO,
        D::ONE,
        &[D::ONE],
        &hi_opts,
        |cx, _, [y], [f], [[jac]]| {
            *jac = D::from(-4);
            *f = cx.mul(jac, y);
            Ok(())
        },
    )?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state[0].precision(), 4200);
    assert!((&r.state[0] * D::from(9) - D::ONE).abs() <= D::new(1, 4197));
    Ok(())
}

#[test]
fn overflow_is_not_a_singular_matrix_retry() -> Test {
    let huge: D = format!("9e{}", numkit::MAX_EXPONENT).parse()?;
    let options = Options {
        initial_step: D::from(2),
        ..controls()
    };
    let result = solve_stiff(
        D::ZERO,
        D::from(2),
        &[D::ONE],
        &options,
        |_, _, _, [f], [[jac]]| {
            *f = D::ZERO;
            *jac = huge.clone();
            Ok(())
        },
    );
    assert_eq!(result, Err(ConversionError::Range));
    Ok(())
}
