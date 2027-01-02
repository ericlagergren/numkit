//! Dormand–Prince tableau, controller and failure modes.
#![cfg(feature = "solve")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    ode::{Options, Stop, solve_rk45},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn controls() -> Options {
    Options {
        precision: 32,
        initial_step: D::from(9),
        absolute_tolerance: D::ONE,
        relative_tolerance: D::ZERO,
        max_attempts: 1000,
    }
}

fn quartic(cx: &mut Context, t: &D, _: &[D], out: &mut [D]) -> Result<(), ConversionError> {
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(cx.rounding, Rounding::HalfEven);
    let square = cx.mul(t, t);
    out.fill(cx.mul(&square, &square));
    cx.rounding = Rounding::Floor;
    cx.raise(Status::INEXACT);
    Ok(())
}

#[test]
fn exact_stages_and_both_endpoint_calls() -> Test {
    // y' = t^4 on [0,±9]. Exact tableau substitution gives the
    // states below and error |71 h^5/270000| = 15.5277.
    let opts = Options {
        initial_step: D::from(12),
        absolute_tolerance: D::new(155277, 4),
        ..controls()
    };
    let sixth = Context::new(32)?.div(&D::from(-583929), &D::from(5500));
    let nodes = [0, 18, 27, 72, 80, 90, 90].map(|x| D::new(x, 1));
    let states = [
        D::ZERO,
        D::ZERO,
        D::new(2125764, 5),
        D::new(134789184, 5),
        D::new(-3430944, 3),
        sixth,
        D::new(118098, 1),
    ];
    for sign in [D::ONE, -D::ONE] {
        let end = &sign * D::from(9);
        let mut calls = Vec::new();
        let r = solve_rk45(D::ZERO, end.clone(), &[D::ZERO], &opts, |cx, t, y, out| {
            calls.push((t.clone(), y[0].clone()));
            quartic(cx, t, y, out)
        })?;
        assert_eq!((r.stop, r.evaluations), (Stop::Reached, 7));
        assert_eq!(r.time, end);
        assert_eq!(r.state, [&sign * &states[6]]);
        for ((t, y), (a, b)) in calls.iter().zip(nodes.iter().zip(&states)) {
            assert_eq!(*t, &sign * a);
            assert_eq!(*y, &sign * b);
        }
        let trial = r.last.ok_or("missing trial")?;
        assert_eq!(trial.step, end);
        assert_eq!(trial.ratio, D::ONE);
        assert_eq!(
            trial.errors,
            core::slice::from_ref(&opts.absolute_tolerance)
        );
    }
    Ok(())
}

#[test]
fn retry_and_endpoint_reuse() -> Test {
    let mut opts = controls();
    for budget in 0..=3 {
        opts.max_attempts = budget;
        let mut times = Vec::new();
        let r = solve_rk45(D::ZERO, D::from(9), &[D::ZERO], &opts, |cx, t, y, out| {
            times.push(t.clone());
            quartic(cx, t, y, out)
        })?;
        assert_eq!(
            r.stop,
            if budget == 3 {
                Stop::Reached
            } else {
                Stop::Limit
            }
        );
        assert_eq!(r.rejected, budget.min(1));
        assert_eq!(r.accepted, budget.saturating_sub(1));
        assert_eq!(r.evaluations, if budget == 0 { 0 } else { 1 + 6 * budget });
        assert_eq!(times.len(), r.evaluations as usize);
        let time = D::new(45 * i128::from(r.accepted), 1);
        assert_eq!(r.time, time);
        assert_eq!(
            r.state,
            [&time * &time * &time * &time * &time / D::from(5)]
        );
        if budget == 0 {
            assert!(r.last.is_none());
            continue;
        }
        let last = r.last.ok_or("missing trial")?;
        if budget == 1 {
            assert_eq!(last.errors, [D::new(155277, 4)]);
        } else {
            assert_eq!(last.errors, [D::new(485240625, 9)]);
            assert_eq!(times[7], D::new(9, 1)); // first retry node
        }
        if budget == 3 {
            assert_eq!(times[13], D::new(54, 1)); // first next-step node
        }
    }
    Ok(())
}

#[test]
fn growth_boundary_and_component_scaling() -> Test {
    for (tol, stop, reached) in [(4968864, Stop::Reached, 27), (4968863, Stop::Limit, 18)] {
        let opts = Options {
            absolute_tolerance: D::new(tol, 4),
            max_attempts: 2,
            ..controls()
        };
        let r = solve_rk45(D::ZERO, D::from(27), &[D::ZERO], &opts, quartic)?;
        assert_eq!((r.stop, r.time, r.accepted), (stop, D::from(reached), 2));
    }
    let opts = Options {
        relative_tolerance: D::new(1, 6),
        max_attempts: 1,
        ..controls()
    };
    let large = D::new(1, -9);
    let r = solve_rk45(
        D::ZERO,
        D::from(9),
        core::slice::from_ref(&large),
        &opts,
        quartic,
    )?;
    assert_eq!(r.stop, Stop::Reached);
    let r = solve_rk45(D::ZERO, D::from(9), &[large, D::ZERO], &opts, quartic)?;
    assert_eq!((r.stop, r.accepted, r.rejected), (Stop::Limit, 0, 1));
    Ok(())
}

#[test]
fn autonomous_reuse_and_convergence() -> Test {
    // Restarting at t=1 recomputes the slope at the accepted state.
    // A continuous solve must reuse k7, not k6, at that same time.
    let run = |start: i32, end: i32, y: &[D], places| {
        let opts = Options {
            initial_step: D::ONE,
            absolute_tolerance: D::new(1, places),
            ..controls()
        };
        solve_rk45(
            D::from(start),
            D::from(end),
            y,
            &opts,
            |_, _, state, out| {
                out.clone_from_slice(state);
                Ok(())
            },
        )
    };
    let two = run(0, 2, &[D::ONE], 2)?;
    let first = run(0, 1, &[D::ONE], 2)?;
    let second = run(1, 2, &first.state, 2)?;
    assert_eq!((two.stop, two.evaluations), (Stop::Reached, 13));
    assert_eq!(two.state, second.state);
    assert_eq!(two.last, second.last);
    let e: D = "2.7182818284590452353602874713526624977572471".parse()?;
    let coarse = run(0, 1, &[D::ONE], 5)?;
    let fine = run(0, 1, &[D::ONE], 10)?;
    assert_eq!((coarse.stop, fine.stop), (Stop::Reached, Stop::Reached));
    assert!(fine.accepted > coarse.accepted && fine.rejected > 0);
    let error = (&fine.state[0] - &e).abs();
    assert!(error < (&coarse.state[0] - &e).abs());
    assert!(error < D::new(2, 9), "{error}");
    assert_eq!(fine.evaluations, 1 + 6 * (fine.accepted + fine.rejected));
    Ok(())
}

#[test]
fn oscillator_and_stiff_rejection() -> Test {
    let mut opts = Options {
        absolute_tolerance: D::new(1, 10),
        ..controls()
    };
    let cos: D = "0.54030230586813971740093660744297660373231041".parse()?;
    let sin: D = "0.84147098480789650665250232163029899962256304".parse()?;
    for end in [D::ONE, -D::ONE] {
        let r = solve_rk45(
            D::ZERO,
            end.clone(),
            &[D::ONE, D::ZERO],
            &opts,
            |_, t, y, out| {
                assert!(t.abs() <= D::ONE);
                out[0] = y[1].clone();
                out[1] = -&y[0];
                Ok(())
            },
        )?;
        assert_eq!((r.stop, &r.time), (Stop::Reached, &end));
        assert!((&r.state[0] - &cos).abs() < D::new(1, 8));
        assert!((&r.state[1] + &end * &sin).abs() < D::new(1, 8));
    }
    opts.max_attempts = 3;
    let r = solve_rk45(D::ZERO, D::ONE, &[D::ONE], &opts, |cx, _, y, out| {
        out[0] = cx.mul(&D::from(-1000000), &y[0]);
        Ok(())
    })?;
    assert_eq!((r.stop, r.rejected, r.evaluations), (Stop::Limit, 3, 19));
    assert_eq!((r.time, r.state), (D::ZERO, vec![D::ONE]));
    assert!(r.last.ok_or("missing rejection")?.ratio > D::ONE);
    Ok(())
}

#[test]
fn clip_before_rounding_the_remaining_distance() -> Test {
    // At five digits the exact step rounds up to 1.0013, while
    // adding it to 100 rounds down to 101 and leaves an unusable tail.
    let opts = Options {
        precision: 5,
        initial_step: D::new(100126, 5),
        max_attempts: 2,
        ..controls()
    };
    for sign in [D::ONE, -D::ONE] {
        let start = &sign * D::from(100);
        let end = &sign * D::new(10100126, 5);
        let r = solve_rk45(start, end.clone(), &[D::ZERO], &opts, |_, _, _, out| {
            out.fill(D::ONE);
            Ok(())
        })?;
        assert_eq!((r.stop, r.time, r.accepted), (Stop::Reached, end, 1));
    }
    Ok(())
}

#[test]
fn time_and_state_resolution() -> Test {
    let opts = Options {
        precision: 3,
        ..controls()
    };
    let r = solve_rk45(D::ONE, D::ONE, &[D::ZERO], &opts, |_, _, _, _| {
        Err(ConversionError::Invalid)
    })?;
    assert_eq!((r.stop, r.evaluations), (Stop::Reached, 0));
    let r = solve_rk45(D::from(1000), D::from(1001), &[D::ONE], &opts, quartic)?;
    assert_eq!((r.stop, r.evaluations, r.last), (Stop::Resolution, 0, None));
    let r = solve_rk45(D::ZERO, D::ONE, &[D::from(1000)], &opts, |_, _, _, out| {
        out.fill(D::ONE);
        Ok(())
    })?;
    assert_eq!(
        (r.stop, r.evaluations, r.rejected),
        (Stop::Resolution, 7, 1)
    );
    assert_eq!(r.last.ok_or("missing estimate")?.errors, [D::ZERO]);
    assert_eq!(r.state, [D::from(1000)]);
    Ok(())
}

#[test]
fn validation_and_callback_failures() {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};
    let run = |opts: Options, initial: &[D]| {
        solve_rk45(D::ZERO, D::ONE, initial, &opts, |_, _, _, _| Err(Inexact))
    };
    assert_eq!(run(controls(), &[]), Err(Invalid));
    assert_eq!(run(controls(), &[D::INFINITY]), Err(NonFinite));
    let large = Options {
        max_attempts: Options::MAX_ATTEMPTS + 1,
        ..controls()
    };
    assert_eq!(run(large, &[D::ZERO]), Err(Inexact));
    let mut calls = 0;
    let result = solve_rk45(D::ZERO, D::ONE, &[D::ZERO], &controls(), |_, _, _, out| {
        calls += 1;
        out.fill(D::ZERO);
        if calls == 7 { Err(Inexact) } else { Ok(()) }
    });
    assert_eq!(result, Err(Inexact));
    let mut calls = 0;
    let result = solve_rk45(
        D::ZERO,
        D::from(18),
        &[D::ZERO],
        &controls(),
        |_, _, _, out| {
            calls += 1;
            if calls != 8 {
                out.fill(D::ZERO);
            }
            Ok(())
        },
    );
    assert_eq!(result, Err(NonFinite));
    let result = solve_rk45(D::ZERO, D::ONE, &[D::ZERO], &controls(), |cx, _, _, out| {
        cx.raise(Status::UNDERFLOW);
        out.fill(D::ZERO);
        Ok(())
    });
    assert_eq!(result, Err(Range));
    // An unallocatable exact numerator span fails with Range.
    let tiny = "1e-1000000000000000".parse::<D>();
    assert!(tiny.is_ok());
    if let Ok(tiny) = tiny {
        let result = solve_rk45(D::ZERO, D::ONE, &[D::ZERO], &controls(), |_, t, _, out| {
            out.fill(if t.is_zero() { D::ONE } else { tiny.clone() });
            Ok(())
        });
        assert_eq!(result, Err(Range));
    }
}

#[test]
fn beyond_old_component_precision_and_span_limits() -> Test {
    // 1,050 components (> 1,024): y_i' = 5 t^4, y_i(0) = i -> y_i(1) = i + 1.
    let n = Options::MAX_COMPONENTS + 26;
    let initial: Vec<D> = (0..n).map(D::from).collect();
    let opts = Options {
        initial_step: D::ONE,
        absolute_tolerance: D::ONE,
        ..controls()
    };
    let r = solve_rk45(D::ZERO, D::ONE, &initial, &opts, |cx, t, _, out| {
        let t2 = cx.mul(t, t);
        let t4 = cx.mul(&t2, &t2);
        out.fill(cx.mul(&D::from(5), &t4));
        Ok(())
    })?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state.len(), n);
    for (i, y) in r.state.iter().enumerate() {
        assert!((y - D::from(i + 1)).abs() < D::new(1, 28), "{y}");
    }

    // 4,200 significant digits (> 4,096): y' = t, y(0) = 1/3 -> y(1) = 5/6.
    let mut hi_cx = Context::new(4200)?;
    let third = hi_cx.div(&D::ONE, &D::from(3));
    let hi_opts = Options {
        precision: 4200,
        initial_step: D::ONE,
        absolute_tolerance: D::ONE,
        ..controls()
    };
    let r = solve_rk45(D::ZERO, D::ONE, &[third], &hi_opts, |_, t, _, out| {
        out.fill(t.clone());
        Ok(())
    })?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state[0].precision(), 4200);
    assert!((&r.state[0] * D::from(6) - D::from(5)).abs() <= D::new(1, 4198));

    // Span above 12,288 places succeeds without artificial DecimalDot limits.
    let r = solve_rk45(D::ZERO, D::ONE, &[D::ZERO], &controls(), |_, t, _, out| {
        out.fill(if t.is_zero() {
            D::ONE
        } else {
            D::new(1, 13000)
        });
        Ok(())
    })?;
    assert_eq!(r.stop, Stop::Reached);
    assert!(r.state[0] > D::ZERO);
    Ok(())
}
