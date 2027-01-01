//! Variable-step backward differentiation and implicit solve diagnostics.
#![cfg(feature = "solve")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    ode::{BdfReport, Options, Stop, solve_bdf2},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn controls() -> Options {
    Options {
        precision: 32,
        initial_step: D::ONE,
        absolute_tolerance: D::from(2),
        relative_tolerance: D::ZERO,
        max_attempts: 1000,
    }
}

fn ramp(
    _: &mut Context,
    t: &D,
    _: &[D; 1],
    [f]: &mut [D; 1],
    [[jac]]: &mut [[D; 1]; 1],
) -> Result<(), ConversionError> {
    *f = t.clone();
    *jac = D::ZERO;
    Ok(())
}

#[test]
fn backward_euler_start_and_variable_history() -> Test {
    // y'=t. Startup gives 3/4. With h=2,k=1 the next increment
    // is (4*3/4 + 6*3)/5 = 21/5. A clipped h=1/2 then adds 49/30.
    for sign in [D::ONE, -D::ONE] {
        for (end, state, error, step, calls) in [
            (10, (3, 4), (1, 4), 10, 6),
            (30, (99, 20), (9, 5), 20, 10),
            (35, (79, 12), (7, 60), 5, 14),
        ] {
            let t = &sign * D::new(end, 1);
            let r = solve_bdf2(D::ZERO, t.clone(), &[D::ZERO], &controls(), 1, ramp)?;
            assert_eq!((r.singular, r.nonconverged), (0, 0));
            let s = r.solution;
            assert_eq!((s.stop, s.evaluations, s.time), (Stop::Reached, calls, t));
            let x = s.last.ok_or("missing estimate")?;
            assert_eq!(x.step, &sign * D::new(step, 1));
            assert!((&s.state[0] * D::from(state.1) - D::from(state.0)).abs() < D::new(1, 28));
            assert!((&x.errors[0] * D::from(error.1) - D::from(error.0)).abs() < D::new(1, 28));
        }
    }
    Ok(())
}

#[test]
fn rejection_keeps_accepted_history_and_partial_solution() -> Test {
    // Ratio 1/4 doubles after startup. Error 9/5 then rejects.
    // Retrying from 3/4 with h=1 gives 3/4 + (3/4 + 4)/3 = 7/3.
    for budget in 0..=4 {
        let opts = Options {
            absolute_tolerance: D::ONE,
            max_attempts: budget,
            ..controls()
        };
        let r = solve_bdf2(D::ZERO, D::from(3), &[D::ZERO], &opts, 1, ramp)?.solution;
        let accepted = budget - u32::from(budget >= 2);
        assert_eq!(
            r.stop,
            if budget == 4 {
                Stop::Reached
            } else {
                Stop::Limit
            }
        );
        assert_eq!(r.accepted, accepted);
        assert_eq!(r.time, D::from(accepted));
        assert_eq!(r.rejected, budget - accepted);
        assert_eq!(r.evaluations, if budget == 0 { 0 } else { 4 * budget + 2 });
        match budget {
            0 => assert!(r.last.is_none()),
            1 | 2 => {
                assert_eq!(r.state, [D::new(75, 2)]);
                let expected = if budget == 2 {
                    D::new(18, 1)
                } else {
                    D::new(25, 2)
                };
                assert_eq!(r.last.ok_or("missing ratio")?.ratio, expected);
            }
            3 => assert!((&r.state[0] * D::from(3) - D::from(7)).abs() < D::new(1, 28)),
            _ => assert!((&r.state[0] * D::from(36) - D::from(175)).abs() < D::new(1, 28)),
        }
    }
    Ok(())
}

#[test]
fn rejected_startup_has_no_history() -> Test {
    for budget in [1, 2] {
        let opts = Options {
            absolute_tolerance: D::new(1, 1),
            max_attempts: budget,
            ..controls()
        };
        let s = solve_bdf2(D::ZERO, D::ONE, &[D::ZERO], &opts, 1, ramp)?.solution;
        assert_eq!(
            (s.stop, s.rejected, s.evaluations),
            (Stop::Limit, 1, 6 * budget)
        );
        assert_eq!(
            s.state,
            [if budget == 1 {
                D::ZERO
            } else {
                D::new(1875, 4)
            }]
        );
        assert_eq!(s.time, if budget == 1 { D::ZERO } else { D::new(5, 1) });
    }
    Ok(())
}

#[test]
fn ratio_guard_uses_represented_times() -> Test {
    // At p=3 growing 0.08 to 0.16 at t=10 would round to 10.2
    // under nearest rounding, a step ratio of 2.5. Round inward.
    for sign in [D::ONE, -D::ONE] {
        let opts = Options {
            precision: 3,
            initial_step: D::new(8, 2),
            max_attempts: 2,
            ..controls()
        };
        let r = solve_bdf2(
            &sign * D::new(992, 2),
            &sign * D::from(11),
            &[D::ONE],
            &opts,
            1,
            |_, _, _, [f], [[jac]]| {
                *f = D::ZERO;
                *jac = D::ZERO;
                Ok(())
            },
        )?
        .solution;
        assert_eq!((r.stop, r.accepted, r.evaluations), (Stop::Limit, 2, 5));
        assert_eq!(r.time, &sign * D::new(101, 1));
        assert_eq!(r.last.ok_or("missing trial")?.step, &sign * D::new(1, 1));
    }
    Ok(())
}

#[test]
fn stiff_linear_solution_across_zero_and_large_decay() -> Test {
    // Moving equilibrium y=t, f(t,y)=1−1000(y−t).
    for sign in [D::ONE, -D::ONE] {
        let opts = Options {
            initial_step: D::new(5, 1),
            absolute_tolerance: D::new(1, 16),
            ..controls()
        };
        let s = solve_bdf2(
            -&sign,
            sign.clone(),
            &[-&sign],
            &opts,
            3,
            |cx, t, [y], [f], [[jac]]| {
                assert_eq!(cx.status(), Status::EMPTY);
                assert_eq!(cx.rounding, Rounding::HalfEven);
                *jac = D::from(-1000);
                *f = cx.fma(jac, &(y - t), &D::ONE);
                cx.rounding = Rounding::Floor;
                cx.raise(Status::INEXACT);
                Ok(())
            },
        )?
        .solution;
        assert_eq!((s.stop, s.accepted, s.evaluations), (Stop::Reached, 3, 14));
        assert_eq!(s.state, [sign]);
        assert_eq!(s.last.ok_or("missing trial")?.errors, [D::ZERO]);
    }
    // For λ=−10^6, y1=1/500001², y3=(9*y1−4)/(5+6*10^6).
    let opts = Options {
        absolute_tolerance: D::new(1, 3),
        ..controls()
    };
    let s = solve_bdf2(
        D::ZERO,
        D::from(3),
        &[D::ONE],
        &opts,
        4,
        |cx, _, [y], [f], [[jac]]| {
            *jac = D::from(-1_000_000);
            *f = cx.mul(jac, y);
            Ok(())
        },
    )?
    .solution;
    assert_eq!((s.stop, s.accepted, s.rejected), (Stop::Reached, 2, 0));
    let residual =
        (&s.state[0] * D::from(6_000_005) + D::from(4)) * D::from(500001_i64.pow(2)) - D::from(9);
    assert!(residual.abs() < D::new(1, 10), "{residual}");
    Ok(())
}

#[test]
fn singular_pivot_retries_and_rolls_back() -> Test {
    let run = |budget| {
        solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ONE],
            &Options {
                max_attempts: budget,
                ..controls()
            },
            2,
            |_, _, [y], [f], [[jac]]| {
                *f = y.clone();
                *jac = D::ONE;
                Ok(())
            },
        )
    };
    let r = run(1)?;
    assert_eq!((r.singular, r.nonconverged), (1, 0));
    let s = r.solution;
    assert_eq!(
        (s.stop, s.accepted, s.rejected, s.evaluations),
        (Stop::Limit, 0, 1, 1)
    );
    assert_eq!((s.state, s.time, s.last), (vec![D::ONE], D::ZERO, None));
    let r = run(3)?;
    assert_eq!(r.singular, 1);
    let s = r.solution;
    assert_eq!(
        (s.stop, s.accepted, s.rejected, s.evaluations),
        (Stop::Reached, 2, 1, 11)
    );
    // Startup 16/9, then (4*16/9 − 1)/(3 − 1) = 55/18.
    assert!((&s.state[0] * D::from(18) - D::from(55)).abs() < D::new(1, 28));
    // A singular last half discards the successful midpoint.
    let r = solve_bdf2(
        D::ZERO,
        D::ONE,
        &[D::ONE],
        &Options {
            max_attempts: 1,
            ..controls()
        },
        3,
        |cx, t, [y], [f], [[jac]]| {
            *jac = t + t;
            *f = cx.mul(jac, y);
            Ok(())
        },
    )?;
    assert_eq!((r.singular, r.solution.evaluations), (1, 5));
    assert_eq!((r.solution.state, r.solution.time), (vec![D::ONE], D::ZERO));
    Ok(())
}

#[test]
fn small_correction_does_not_hide_large_residual_or_conversely() -> Test {
    // Supply wrong Jacobians intentionally. One case produces a tiny
    // correction with residual near one. The other leaves a small
    // residual and amplifies its next correction by 10^6.
    for (forcing, jac) in [
        (D::ONE, D::from(-1_000_000)),
        (D::new(1, 9), D::new(999999, 6)),
    ] {
        let opts = Options {
            max_attempts: 1,
            absolute_tolerance: D::new(1, 1),
            ..controls()
        };
        let r = solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &opts,
            1,
            |_, _, _, [f], [[j]]| {
                *f = forcing.clone();
                *j = jac.clone();
                Ok(())
            },
        )?;
        assert_eq!((r.singular, r.nonconverged), (0, 1));
        let s = r.solution;
        assert_eq!(
            (s.stop, s.accepted, s.rejected, s.evaluations),
            (Stop::Limit, 0, 1, 2)
        );
        assert_eq!((s.time, s.last), (D::ZERO, None));
    }
    Ok(())
}

#[test]
fn nonlinear_recheck_and_convergence() -> Test {
    // y' = -y², y(0)=1, y(1)=1/2.
    let mut previous = D::ONE;
    for places in [2, 3, 4] {
        let opts = Options {
            absolute_tolerance: D::new(1, places),
            ..controls()
        };
        let mut calls = 0;
        let r = solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ONE],
            &opts,
            10,
            |cx, _, [y], [f], [[j]]| {
                *f = -cx.mul(y, y);
                *j = -cx.add(y, y);
                calls += 1;
                Ok(())
            },
        )?;
        let s = r.solution;
        assert_eq!((s.stop, s.evaluations), (Stop::Reached, calls));
        assert!(s.rejected > 0 && calls > 4 * (s.accepted + s.rejected));
        let error = (&s.state[0] - D::new(5, 1)).abs();
        assert!(error < previous, "{error} vs {previous}");
        previous = error;
    }
    assert!(previous < D::new(1, 3));
    Ok(())
}

#[test]
fn pivot_exchange_and_stationary_component() -> Test {
    let s = solve_bdf2(
        D::ZERO,
        D::ONE,
        &[D::ONE, D::ZERO, D::from(7)],
        &controls(),
        2,
        |_, _, [x, y, _], [f, g, h], jac| {
            *f = x + y;
            *g = D::from(-2) * x - D::from(4) * y;
            *h = D::ZERO;
            *jac = [
                [D::ONE, D::ONE, D::ZERO],
                [D::from(-2), D::from(-4), D::ZERO],
                [D::ZERO, D::ZERO, D::ZERO],
            ];
            Ok(())
        },
    )?
    .solution;
    assert_eq!(s.stop, Stop::Reached);
    assert_eq!(s.state, [D::new(2125, 3), D::new(-875, 3), D::from(7)]);
    Ok(())
}

#[test]
fn newton_budget_above_32_reaches_the_error_estimate() -> Test {
    // For y′ = −y² the first backward Euler equation is z² + z = 10²⁴.
    // Starting at 10²⁴, the early Newton iterates roughly halve. The
    // positive root is below 10¹² and still far away after 32 updates.
    let run = |limit| {
        solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::new(1, -24)],
            &Options {
                max_attempts: 1,
                precision: 64,
                ..controls()
            },
            limit,
            |cx, _, [y], [f], [[jac]]| {
                *f = -cx.mul(y, y);
                *jac = -cx.add(y, y);
                Ok(())
            },
        )
    };
    let short = run(BdfReport::MAX_NEWTON)?;
    assert_eq!(short.nonconverged, 1);
    assert_eq!(short.solution.evaluations, 33);
    assert!(short.solution.last.is_none());
    let long = run(64)?;
    assert_eq!((long.nonconverged, long.singular), (0, 0));
    assert_eq!(
        (long.solution.stop, long.solution.rejected),
        (Stop::Limit, 1)
    );
    assert!(
        long.solution
            .last
            .as_ref()
            .ok_or("missing error estimate")?
            .ratio
            > D::ONE
    );
    assert_eq!(long, run(u32::MAX)?);
    Ok(())
}

#[test]
fn preflight_and_hard_work_limits() -> Test {
    use ConversionError::{Invalid, Range};
    let large = vec![D::ZERO; 512];
    let oversized: &[D; 512] = large.as_slice().try_into()?;
    let budget_zero = Options {
        max_attempts: 0,
        ..controls()
    };
    let large_stop = solve_bdf2(
        D::ZERO,
        D::ONE,
        oversized,
        &budget_zero,
        1,
        |_, _, _, _, _| Err(Invalid),
    )?;
    assert_eq!(
        (large_stop.solution.stop, large_stop.solution.evaluations),
        (Stop::Limit, 0)
    );
    assert_eq!(
        solve_bdf2(D::ZERO, D::ONE, &[], &controls(), 1, |_, _, _, _, _| Err(
            Range
        )),
        Err(Invalid)
    );
    assert_eq!(
        solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &controls(),
            0,
            |_, _, _, _, _| Err(Invalid)
        ),
        Err(Range)
    );
    assert_eq!(
        solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &Options {
                precision: Context::MAX_PRECISION + 1,
                ..controls()
            },
            1,
            |_, _, _, _, _| Err(Invalid)
        ),
        Err(Range)
    );
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &Options {
                precision: Context::MAX_PRECISION,
                ..controls()
            },
            1,
            |_, _, _, _, _| Err(Invalid)
        ),
        Err(Range)
    );
    let r = solve_bdf2(
        D::ONE,
        D::ONE,
        &[D::ZERO],
        &controls(),
        1,
        |_, _, _, _, _| Err(Invalid),
    )?;
    assert_eq!(
        (r.solution.stop, r.solution.evaluations),
        (Stop::Reached, 0)
    );
    let r = solve_bdf2(
        D::ZERO,
        D::ONE,
        &[const { D::ZERO }; 16],
        &Options {
            max_attempts: u32::MAX,
            ..controls()
        },
        u32::MAX,
        |_, _, _, f, j| {
            f.fill(D::ZERO);
            for row in j {
                row.fill(D::ZERO);
            }
            Ok(())
        },
    )?;
    assert_eq!(
        (r.solution.stop, r.solution.evaluations),
        (Stop::Reached, 3)
    );
    // An unallocatable exact step gap fails with Range before invoking the callback.
    let tiny: D = "1e-1000000000000000".parse()?;
    assert_eq!(
        solve_bdf2(tiny, D::ONE, &[D::ZERO], &controls(), 2, |_, _, _, _, _| {
            Err(Invalid)
        }),
        Err(Range)
    );
    // Exact step gaps above 4,096 digits and sparse canceling residual spans above 20,480 digits now succeed.
    let wide_gap = solve_bdf2(
        D::new(1, 5000),
        D::ONE,
        &[D::ZERO],
        &controls(),
        2,
        |_, _, _, [f], [[jac]]| {
            *f = D::ZERO;
            *jac = D::ZERO;
            Ok(())
        },
    )?;
    assert_eq!(wide_gap.solution.stop, Stop::Reached);
    assert_eq!(wide_gap.solution.state, [D::ZERO]);

    let sparse_cancel = solve_bdf2(D::ZERO, D::ONE, &[D::new(1, -20500)], &controls(), 2, ramp)?;
    assert_eq!(sparse_cancel.solution.stop, Stop::Resolution);
    Ok(())
}

#[test]
fn lost_time_or_component_resolution() -> Test {
    let opts = Options {
        precision: 4,
        ..controls()
    };
    let huge = D::new(1, -20);
    let s = solve_bdf2(
        huge.clone(),
        &huge + D::ONE,
        &[D::ZERO],
        &opts,
        1,
        |_, _, _, _, _| Err(ConversionError::Inexact),
    )?
    .solution;
    assert_eq!((s.stop, s.evaluations), (Stop::Resolution, 0));
    let s = solve_bdf2(
        D::ZERO,
        D::ONE,
        &[huge.clone(), D::ZERO],
        &opts,
        2,
        |_, _, _, f, j| {
            *f = [D::new(1, 4), D::ONE];
            *j = [[D::ZERO, D::ZERO], [D::ZERO, D::ZERO]];
            Ok(())
        },
    )?
    .solution;
    assert_eq!(
        (s.stop, s.rejected, s.evaluations),
        (Stop::Resolution, 1, 2)
    );
    assert_eq!((s.state, s.last), (vec![huge, D::ZERO], None));
    // An exact stationary component retains its additional input digits.
    let fixed = D::new(123456, 5);
    let s = solve_bdf2(
        D::ZERO,
        D::ONE,
        &[fixed.clone(), D::ZERO],
        &opts,
        2,
        |_, _, _, f, j| {
            *f = [D::ZERO, D::ONE];
            *j = [[D::ZERO, D::ZERO], [D::ZERO, D::ZERO]];
            Ok(())
        },
    )?
    .solution;
    assert_eq!(s.stop, Stop::Reached);
    assert_eq!(s.state, [fixed, D::ONE]);
    Ok(())
}

#[test]
fn final_newton_recheck_validates_fresh_callback_data() -> Test {
    use ConversionError::{Inexact, NonFinite, Range};
    for (mode, error) in [(0, Inexact), (1, NonFinite), (2, NonFinite), (3, Range)] {
        let mut count = 0;
        let result = solve_bdf2(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &controls(),
            1,
            |cx, _, _, [f], [[jac]]| {
                count += 1;
                if count == 1 {
                    *f = D::ONE;
                    *jac = D::ZERO;
                    return Ok(());
                }
                if mode == 0 {
                    return Err(Inexact);
                }
                if mode != 1 {
                    *f = D::ONE;
                }
                if mode != 2 {
                    *jac = D::ZERO;
                }
                if mode == 3 {
                    cx.raise(Status::UNDERFLOW);
                }
                Ok(())
            },
        );
        assert_eq!((result, count), (Err(error), 2));
    }
    Ok(())
}

#[test]
fn beyond_old_dimension_and_precision_limits() -> Test {
    // 20-component (> 16) coupled stiff system with exact moving equilibrium y_i(t) = t:
    // f_i(t, y) = 1 - 1000 (y_i - t) + (y_{(i+1)%20} - t), integrated over [0, 3].
    const N: usize = 20;
    let initial = [const { D::ZERO }; N];
    let opts = Options {
        initial_step: D::ONE,
        absolute_tolerance: D::new(1, 3),
        ..controls()
    };
    let report = solve_bdf2(
        D::ZERO,
        D::from(3),
        &initial,
        &opts,
        4,
        |cx, t, y, f, jac| {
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
        },
    )?;
    assert_eq!((report.singular, report.nonconverged), (0, 0));
    assert_eq!(
        (report.solution.stop, report.solution.accepted),
        (Stop::Reached, 2)
    );
    assert_eq!(report.solution.state.len(), N);
    for y in &report.solution.state {
        assert!((y - D::from(3)).abs() < D::new(1, 28), "{y}");
    }

    // 4,200 significant digits (> 4,096): y' = t on [0, 3.5] gives exact 79/12
    // via startup Euler (3/4), variable-step BDF2 (99/20), and clipped step (79/12).
    let hi_opts = Options {
        precision: 4200,
        ..controls()
    };
    let r = solve_bdf2(D::ZERO, D::new(35, 1), &[D::ZERO], &hi_opts, 1, ramp)?;
    assert_eq!((r.singular, r.nonconverged), (0, 0));
    assert_eq!((r.solution.stop, r.solution.accepted), (Stop::Reached, 3));
    assert_eq!(r.solution.state[0].precision(), 4200);
    assert!((&r.solution.state[0] * D::from(12) - D::from(79)).abs() <= D::new(1, 4195));
    Ok(())
}
