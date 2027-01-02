//! Terminal event sampling, interpolation and failure modes.
#![cfg(feature = "solve")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    ode::{
        EventDirection::{Any, Falling, Rising},
        EventOptions,
        EventOutcome::{Event, Integration},
        EventStatus, Options, Stop, solve_rk45, solve_rk45_until,
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn controls() -> Options {
    Options {
        precision: 32,
        initial_step: D::ONE,
        absolute_tolerance: D::ONE,
        relative_tolerance: D::ZERO,
        max_attempts: 100,
    }
}

fn events() -> EventOptions {
    EventOptions {
        direction: Any,
        max_step: None,
        time_tolerance: D::new(1, 12),
        max_bisections: 50,
    }
}

fn constant(_: &mut Context, _: &D, _: &[D], out: &mut [D]) -> Result<(), ConversionError> {
    out.fill(D::ZERO);
    Ok(())
}

#[test]
fn exact_cubic_trajectory_in_both_directions() -> Test {
    for (start, end, direction) in [(D::ZERO, D::ONE, Rising), (D::ONE, D::ZERO, Falling)] {
        for (t, k) in [(D::new(25, 2), 2), (D::new(5, 1), 1), (D::new(75, 2), 2)] {
            let target = &t * &t * &t;
            let run = |direction| {
                solve_rk45_until(
                    start.clone(),
                    end.clone(),
                    &[start.clone(), start.clone()],
                    &controls(),
                    &EventOptions {
                        direction,
                        ..events()
                    },
                    |_, t, _, out| {
                        out[0] = D::from(3) * t * t;
                        out[1] = D::ONE;
                        Ok(())
                    },
                    |cx, time, y| {
                        assert_eq!(cx.status(), Status::EMPTY);
                        assert_eq!(cx.rounding, Rounding::HalfEven);
                        assert_eq!(y[1], *time);
                        cx.raise(Status::INEXACT);
                        cx.rounding = Rounding::Floor;
                        Ok(&y[0] - &target)
                    },
                )
            };
            let report = run(direction)?;
            let Event(hit) = report.outcome else {
                return Err("missing crossing".into());
            };
            assert_eq!(hit.status, EventStatus::Zero);
            assert_eq!(hit.bracket[0], hit.bracket[1]);
            assert_eq!(hit.bracket[0].time, t);
            assert_eq!(hit.bracket[0].state, [target.clone(), t]);
            assert_eq!((hit.accepted, hit.rejected, hit.evaluations), (1, 0, 7));
            assert_eq!((hit.bisections, report.event_evaluations), (k, k + 2));
            assert_eq!(hit.last.ok_or("missing trial")?.step, &end - &start);
            let ignored = run(if direction == Rising { Falling } else { Rising })?;
            let Integration(solution) = ignored.outcome else {
                return Err("wrong direction".into());
            };
            assert_eq!(
                (solution.stop, ignored.event_evaluations),
                (Stop::Reached, 2)
            );
        }
    }
    Ok(())
}

#[test]
fn sign_brackets_enclose_square_root_in_increasing_time() -> Test {
    for (start, end) in [(D::ZERO, D::ONE), (D::ONE, D::ZERO)] {
        let target = D::new(2, 1);
        let report = solve_rk45_until(
            start.clone(),
            end,
            &[start],
            &controls(),
            &events(),
            |_, t, _, out| {
                out.fill(t + t);
                Ok(())
            },
            |cx, _, y| Ok(cx.sub(&y[0], &target)),
        )?;
        let Event(hit) = report.outcome else {
            return Err("missing crossing".into());
        };
        assert_eq!(hit.status, EventStatus::Bracketed);
        assert_eq!((hit.bisections, report.event_evaluations), (40, 42));
        let [lo, hi] = hit.bracket.as_ref();
        assert!(lo.time < hi.time && &hi.time - &lo.time <= events().time_tolerance);
        assert!(lo.value < D::ZERO && hi.value > D::ZERO);
        assert!(&lo.time * &lo.time < target && &hi.time * &hi.time > target);
        for p in [lo, hi] {
            assert!((&p.state[0] - &p.time * &p.time).abs() < D::new(1, 30));
        }
    }
    Ok(())
}

#[test]
fn bisection_limit_and_lost_resolution_are_distinct() -> Test {
    for (precision, places, limit, status) in [
        (32, 1, 0, EventStatus::Limit),
        (32, 12, 5, EventStatus::Limit),
        (32, 1, 4, EventStatus::Bracketed),
        (2, 12, 100, EventStatus::Resolution),
    ] {
        let report = solve_rk45_until(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &Options {
                precision,
                ..controls()
            },
            &EventOptions {
                time_tolerance: D::new(1, places),
                max_bisections: limit,
                ..events()
            },
            constant,
            |cx, t, _| Ok(cx.sub(t, &D::new(333, 3))),
        )?;
        let Event(hit) = report.outcome else {
            return Err("missing bracket".into());
        };
        assert_eq!(hit.status, status);
        assert_eq!(report.event_evaluations, 2 + hit.bisections);
        let [lo, hi] = hit.bracket.as_ref();
        assert!(lo.value < D::ZERO && hi.value > D::ZERO);
        if status == EventStatus::Resolution {
            assert_eq!((&lo.time, &hi.time), (&D::new(33, 2), &D::new(34, 2)));
        } else {
            assert_eq!(hit.bisections, limit);
        }
    }
    Ok(())
}

#[test]
fn large_bisection_budget_uses_only_actual_calls() -> Test {
    // The root is closer to zero than every midpoint tested. Halving the
    // initial width first takes it below 10^-1234 after 4,100 probes,
    // since 2^4099 < 10^1234 < 2^4100.
    for (budget, probes, expected) in [
        (EventOptions::MAX_BISECTIONS + 1, 4097, EventStatus::Limit),
        (u32::MAX, 4100, EventStatus::Bracketed),
    ] {
        let root = D::new(1, 1300);
        let tolerance = D::new(1, 1234);
        let mut calls = 0;
        let report = solve_rk45_until(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &Options {
                max_attempts: u32::MAX,
                ..controls()
            },
            &EventOptions {
                time_tolerance: tolerance.clone(),
                max_bisections: budget,
                ..events()
            },
            constant,
            |cx, t, _| {
                calls += 1;
                Ok(cx.sub(t, &root))
            },
        )?;
        let Event(hit) = report.outcome else {
            return Err("missing crossing".into());
        };
        assert_eq!(hit.status, expected);
        assert_eq!((hit.evaluations, hit.bisections), (7, probes));
        assert_eq!(report.event_evaluations, probes + 2);
        assert_eq!(calls, report.event_evaluations);
        let [lo, hi] = hit.bracket.as_ref();
        assert!(lo.time == D::ZERO && hi.time > root);
        assert_eq!(hi.time <= tolerance, expected == EventStatus::Bracketed);
    }
    Ok(())
}

#[test]
fn only_accepted_endpoints_trigger_events() -> Test {
    let derivative = |_: &mut Context, t: &D, _: &[D], out: &mut [D]| {
        out.fill(t * t * t * t);
        Ok(())
    };
    for attempts in 0..=3 {
        let opts = Options {
            initial_step: D::from(9),
            max_attempts: attempts,
            ..controls()
        };
        let mut samples = Vec::new();
        let report = solve_rk45_until(
            D::ZERO,
            D::from(9),
            &[D::ZERO],
            &opts,
            &events(),
            derivative,
            |cx, t, _| {
                samples.push(t.clone());
                Ok(cx.sub(t, &D::new(675, 2)))
            },
        )?;
        assert_eq!(report.event_evaluations as usize, samples.len());
        if attempts == 3 {
            let Event(hit) = report.outcome else {
                return Err("missing terminal".into());
            };
            assert_eq!((hit.accepted, hit.rejected, hit.evaluations), (2, 1, 19));
            assert_eq!((hit.status, hit.bisections), (EventStatus::Zero, 1));
            assert_eq!(
                samples,
                [D::ZERO, D::new(45, 1), D::from(9), D::new(675, 2)]
            );
        } else {
            let expected = solve_rk45(D::ZERO, D::from(9), &[D::ZERO], &opts, derivative)?;
            assert_eq!(report.event_evaluations, expected.accepted + 1);
            assert_eq!(report.outcome, Integration(expected));
        }
    }
    Ok(())
}

#[test]
fn initial_zero_requires_any_and_final_zero_counts() -> Test {
    for end in [D::ZERO, D::ONE] {
        for direction in [Any, Rising, Falling] {
            let opts = Options {
                max_attempts: 0,
                ..controls()
            };
            let report = solve_rk45_until(
                D::ZERO,
                end.clone(),
                &[D::ONE],
                &opts,
                &EventOptions {
                    direction,
                    ..events()
                },
                |_, _, _, _| Err(ConversionError::Invalid),
                |_, _, _| Ok(-D::ZERO),
            )?;
            assert_eq!(report.event_evaluations, 1);
            if direction == Any {
                let Event(hit) = report.outcome else {
                    return Err("missing initial zero".into());
                };
                assert_eq!(
                    (hit.status, hit.evaluations, hit.accepted, hit.last),
                    (EventStatus::Zero, 0, 0, None)
                );
                assert_eq!(hit.bracket[0].state, [D::ONE]);
            } else {
                let Integration(r) = report.outcome else {
                    return Err("initial zero triggered".into());
                };
                assert_eq!(
                    r.stop,
                    if end.is_zero() {
                        Stop::Reached
                    } else {
                        Stop::Limit
                    }
                );
            }
        }
    }
    let report = solve_rk45_until(
        D::ZERO,
        D::ONE,
        &[D::ZERO],
        &controls(),
        &EventOptions {
            direction: Rising,
            max_step: Some(D::new(5, 1)),
            ..events()
        },
        constant,
        |_, t, _| Ok(t * (t - D::ONE)),
    )?;
    let Event(hit) = report.outcome else {
        return Err("missing final zero".into());
    };
    assert_eq!(
        (hit.accepted, hit.bisections, hit.status),
        (2, 0, EventStatus::Zero)
    );
    assert_eq!(hit.bracket[0].time, D::ONE);
    Ok(())
}

#[test]
fn maximum_step_can_expose_hidden_roots() -> Test {
    let run = |max_step| {
        solve_rk45_until(
            D::ZERO,
            D::ONE,
            &[D::ZERO],
            &controls(),
            &EventOptions {
                max_step,
                ..events()
            },
            constant,
            |_, t, _| Ok((t - D::new(25, 2)) * (t - D::new(75, 2))),
        )
    };
    let Integration(r) = run(None)?.outcome else {
        return Err("unexpected hit".into());
    };
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    let Event(hit) = run(Some(D::new(25, 2)))?.outcome else {
        return Err("hidden".into());
    };
    assert_eq!(hit.bracket[0].time, D::new(25, 2));
    assert_eq!((hit.bisections, hit.evaluations), (0, 7));
    Ok(())
}

#[test]
fn maximum_step_rounds_inward_and_respects_exact_end() -> Test {
    let opts = Options {
        precision: 4,
        max_attempts: 1,
        initial_step: D::from(5),
        ..controls()
    };
    for (start, end) in [(100, 102), (102, 100)] {
        let r = solve_rk45_until(
            D::from(start),
            D::from(end),
            &[D::ZERO],
            &opts,
            &EventOptions {
                max_step: Some(D::new(109, 2)),
                ..events()
            },
            constant,
            |_, _, _| Ok(D::ONE),
        )?;
        let Integration(sol) = r.outcome else {
            return Err("unexpected event".into());
        };
        assert_eq!((sol.stop, sol.time), (Stop::Limit, D::from(101)));
    }
    // At p=4 the distance rounds up to 1.013 while the proposed
    // endpoint would round down to 101.0, short of the actual target.
    let cap = D::new(101259, 5);
    let end = D::from(100) + &cap;
    let r = solve_rk45_until(
        D::from(100),
        end.clone(),
        &[D::ZERO],
        &opts,
        &EventOptions {
            max_step: Some(cap),
            ..events()
        },
        constant,
        |_, _, _| Ok(D::ONE),
    )?;
    let Integration(sol) = r.outcome else {
        return Err("unexpected event".into());
    };
    assert_eq!((sol.stop, sol.time), (Stop::Reached, end));
    Ok(())
}

#[test]
fn reject_invalid_inputs_and_failures_at_each_sample_type() {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};
    for (options, expected) in [
        (
            EventOptions {
                max_step: Some(D::ZERO),
                ..events()
            },
            Invalid,
        ),
        (
            EventOptions {
                max_step: Some(D::NAN),
                ..events()
            },
            NonFinite,
        ),
        (
            EventOptions {
                time_tolerance: -D::ONE,
                ..events()
            },
            Invalid,
        ),
    ] {
        assert_eq!(
            solve_rk45_until(
                D::ZERO,
                D::ONE,
                &[D::ZERO],
                &controls(),
                &options,
                |_, _, _, _| Err(Inexact),
                |_, _, _| Err(Inexact),
            ),
            Err(expected)
        );
    }
    for at in 1..=3 {
        for error in [Inexact, NonFinite, Range] {
            let mut calls = 0;
            let r = solve_rk45_until(
                D::ZERO,
                D::ONE,
                &[D::ZERO],
                &controls(),
                &events(),
                constant,
                |cx, t, _| {
                    calls += 1;
                    if calls != at {
                        return Ok(cx.sub(t, &D::new(5, 1)));
                    }
                    if error == Range {
                        cx.raise(Status::UNDERFLOW);
                        Ok(D::ONE)
                    } else if error == NonFinite {
                        Ok(D::INFINITY)
                    } else {
                        Err(error)
                    }
                },
            );
            assert_eq!((r, calls), (Err(error), at));
        }
    }
}

#[test]
fn beyond_old_component_and_precision_limits() -> Test {
    // 1,050 components (> 1,024): y_i' = 1, y_i(0) = 0, event y[1049] - 0.5 = 0.
    let n = Options::MAX_COMPONENTS + 26;
    let initial = vec![D::ZERO; n];
    let report = solve_rk45_until(
        D::ZERO,
        D::ONE,
        &initial,
        &controls(),
        &EventOptions {
            direction: Rising,
            ..events()
        },
        |_, _, _, out| {
            out.fill(D::ONE);
            Ok(())
        },
        |cx, _, y| Ok(cx.sub(&y[n - 1], &D::new(5, 1))),
    )?;
    let Event(hit) = report.outcome else {
        return Err("missing event".into());
    };
    assert_eq!(hit.status, EventStatus::Zero);
    assert_eq!(hit.bracket[0].time, D::new(5, 1));
    assert_eq!(hit.bracket[0].state.len(), n);
    assert_eq!(hit.bracket[0].state[n - 1], D::new(5, 1));

    // 4,200 significant digits (> 4,096) with a 4,200-digit event target.
    let mut hi_cx = Context::new(4200)?;
    let target = hi_cx.div(&D::ONE, &D::from(3));
    let report = solve_rk45_until(
        D::ZERO,
        D::ONE,
        &[D::ZERO],
        &Options {
            precision: 4200,
            ..controls()
        },
        &EventOptions {
            direction: Rising,
            time_tolerance: D::new(1, 20),
            max_bisections: 80,
            ..events()
        },
        |_, _, _, out| {
            out.fill(D::ONE);
            Ok(())
        },
        |cx, _, y| Ok(cx.sub(&y[0], &target)),
    )?;
    let Event(hit) = report.outcome else {
        return Err("missing high-precision event".into());
    };
    assert_eq!(hit.status, EventStatus::Bracketed);
    let [lo, hi] = hit.bracket.as_ref();
    assert!(lo.time < target && target < hi.time);
    Ok(())
}
