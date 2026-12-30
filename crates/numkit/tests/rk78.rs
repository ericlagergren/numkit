//! Embedded Fehlberg stages, order selection and error control.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    ode::{Options, Stop, solve_rk78},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn options() -> Options {
    Options {
        precision: 64,
        initial_step: D::ONE,
        absolute_tolerance: D::ONE,
        relative_tolerance: D::ZERO,
        max_attempts: 1000,
    }
}

#[test]
fn exact_stage_references() -> Test {
    // The independent rational tableau in tools/rk78.py also checks
    // all rooted-tree conditions through order eight.
    let mut reference = include_str!("rk78.txt").lines();
    let mut short = Context::new(36)?;
    for equation in ["linear", "forced"] {
        for h in [D::new(25, 2), D::new(-25, 2)] {
            let mut seen = Vec::new();
            let r = solve_rk78(
                D::ZERO,
                h.clone(),
                &[D::ONE],
                &options(),
                |cx, t, y, out| {
                    assert_eq!(cx.status(), Status::EMPTY);
                    assert_eq!(cx.rounding, Rounding::HalfEven);
                    seen.push((t.clone(), y[0].clone()));
                    out[0] = if equation == "linear" {
                        y[0].clone()
                    } else {
                        cx.fma(&y[0], &y[0], t)
                    };
                    cx.rounding = Rounding::Floor;
                    cx.raise(Status::INEXACT);
                    Ok(())
                },
            )?;
            assert_eq!(
                (r.time, r.stop, r.evaluations),
                (h.clone(), Stop::Reached, 13)
            );
            // The repeated times have distinct states.
            for (i, j) in [(0, 11), (3, 7), (10, 12)] {
                assert_eq!(seen[i].0, seen[j].0);
                assert_ne!(seen[i].1, seen[j].1);
            }
            let trial = r.last.ok_or("missing trial")?;
            assert_eq!(trial.step, h);
            assert_eq!(trial.ratio, trial.errors[0]);
            seen.push((r.state[0].clone(), trial.errors[0].clone()));
            for (i, (x, y)) in seen.iter().enumerate() {
                let [name, step, stage, a, b]: [&str; 5] = reference
                    .next()
                    .ok_or("missing reference")?
                    .split_whitespace()
                    .collect::<Vec<_>>()
                    .try_into()
                    .map_err(|_| "invalid row")?;
                assert_eq!(name, equation);
                assert_eq!(step.parse::<D>()?, h);
                if i == 13 {
                    assert_eq!(stage, "result");
                } else {
                    assert_eq!(stage.parse::<usize>()?, i + 1);
                }
                assert_eq!(short.round(x), a.parse::<D>()?);
                assert_eq!(short.round(y), b.parse::<D>()?);
            }
        }
    }
    assert!(reference.next().is_none());
    Ok(())
}

#[test]
fn rejected_steps_and_restarting_after_acceptance() -> Test {
    let mut opts = Options {
        absolute_tolerance: D::new(1, 7),
        ..options()
    };
    for budget in 0..=3 {
        opts.max_attempts = budget;
        let mut trace = Vec::new();
        let r = solve_rk78(D::ZERO, D::ONE, &[D::ONE], &opts, |_, t, y, out| {
            trace.push((t.clone(), y[0].clone()));
            out.clone_from_slice(y);
            Ok(())
        })?;
        let calls = [0, 13, 25, 38][budget as usize];
        assert_eq!(trace.len(), calls);
        assert_eq!(r.evaluations as usize, calls);
        assert_eq!(
            (r.accepted, r.rejected),
            (budget.saturating_sub(1), budget.min(1))
        );
        assert_eq!(
            r.stop,
            if budget == 3 {
                Stop::Reached
            } else {
                Stop::Limit
            }
        );
        assert_eq!(r.time, D::new(5 * i128::from(r.accepted), 1));
        if budget <= 1 {
            assert_eq!(r.state, [D::ONE]);
        }
        if budget == 1 {
            assert!(r.last.ok_or("missing rejection")?.ratio > D::ONE);
        }
        if budget == 3 {
            assert!(trace[13].0 > D::ZERO);
            assert_eq!(trace[24].0, trace[25].0);
            assert_ne!(trace[24].1, trace[25].1);
        }
    }
    Ok(())
}

#[test]
fn growth_threshold() -> Test {
    // Only the starting derivative is nonzero. Stage 12 revisits
    // t=0 with a nonzero state. This isolates the coefficient 41/840.
    for (tol, time, stop) in [(10496, 3, Stop::Reached), (10495, 2, Stop::Limit)] {
        let opts = Options {
            absolute_tolerance: D::from(tol),
            max_attempts: 2,
            ..options()
        };
        let r = solve_rk78(D::ZERO, D::from(3), &[D::ZERO], &opts, |_, t, y, out| {
            out.fill(if t.is_zero() && y[0].is_zero() {
                D::from(840)
            } else {
                D::ZERO
            });
            Ok(())
        })?;
        assert_eq!((r.stop, r.time, r.evaluations), (stop, D::from(time), 26));
    }
    Ok(())
}

#[test]
fn time_only_can_hide_error() -> Test {
    // y' = t^8. The eighth-order quadrature gives 4321/38880 on
    // [0,1], whereas the integral is 1/9. Both formulas agree.
    let opts = Options {
        absolute_tolerance: D::new(1, 30),
        ..options()
    };
    let run = |start, end, y| {
        solve_rk78(start, end, &[y], &opts, |cx, t, _, out| {
            let t2 = cx.mul(t, t);
            let t4 = cx.mul(&t2, &t2);
            out.fill(cx.mul(&t4, &t4));
            Ok(())
        })
    };
    let one = run(D::ZERO, D::ONE, D::ZERO)?;
    assert_eq!((one.stop, one.accepted), (Stop::Reached, 1));
    assert_eq!(one.last.ok_or("missing trial")?.errors, [D::ZERO]);
    let mut cx = Context::new(40)?;
    assert_eq!(
        cx.round(&one.state[0]),
        cx.div(&D::from(4321), &D::from(38880))
    );
    let exact = cx.div(&D::ONE, &D::from(9));
    let error = (&one.state[0] - &exact).abs();
    assert!(error > opts.absolute_tolerance);
    let half = D::new(5, 1);
    let left = run(D::ZERO, half.clone(), D::ZERO)?;
    let right = run(half, D::ONE, left.state[0].clone())?;
    assert!((&right.state[0] - &exact).abs() * D::from(250) < error);
    Ok(())
}

#[test]
fn convergence_in_both_directions() -> Test {
    for (end, reference) in [
        (D::ONE, "2.7182818284590452353602874713526624977572471"),
        (-D::ONE, "0.36787944117144232159552377016146086744581113"),
    ] {
        let exact = reference.parse::<D>()?;
        let run = |places| {
            let opts = Options {
                absolute_tolerance: D::new(1, places),
                ..options()
            };
            solve_rk78(D::ZERO, end.clone(), &[D::ONE], &opts, |_, t, y, out| {
                assert!(t.abs() <= D::ONE);
                out.clone_from_slice(y);
                Ok(())
            })
        };
        let coarse = run(7)?;
        let fine = run(15)?;
        assert_eq!((coarse.stop, fine.stop), (Stop::Reached, Stop::Reached));
        assert_eq!(fine.time, end);
        assert!(fine.accepted > coarse.accepted && fine.rejected > 0);
        assert_eq!(fine.evaluations, 13 * fine.accepted + 12 * fine.rejected);
        let error = (&fine.state[0] - &exact).abs();
        assert!(error < (&coarse.state[0] - &exact).abs());
        assert!(error < D::new(1, 13));
    }
    Ok(())
}

#[test]
fn stops_and_callback_errors() -> Test {
    use ConversionError::{Inexact, Invalid, NonFinite};
    let opts = Options {
        precision: 2,
        ..options()
    };
    let never = |_: &mut Context, _: &D, _: &[D], _: &mut [D]| Err(Inexact);
    assert_eq!(solve_rk78(D::ZERO, D::ONE, &[], &opts, never), Err(Invalid));
    let r = solve_rk78(D::ONE, D::ONE, &[D::ONE], &opts, never)?;
    assert_eq!((r.stop, r.evaluations), (Stop::Reached, 0));
    let r = solve_rk78(D::from(10), D::from(11), &[D::ONE], &opts, never)?;
    assert_eq!((r.stop, r.evaluations), (Stop::Resolution, 0));
    let r = solve_rk78(D::ZERO, D::ONE, &[D::from(100)], &opts, |_, _, _, out| {
        out.fill(D::ONE);
        Ok(())
    })?;
    assert_eq!(
        (r.stop, r.rejected, r.evaluations),
        (Stop::Resolution, 1, 13)
    );
    for failure in [Inexact, NonFinite] {
        let mut calls = 0;
        let r = solve_rk78(D::ZERO, D::ONE, &[D::ONE], &opts, |_, _, _, out| {
            calls += 1;
            if calls < 13 {
                out.fill(D::ZERO);
            } else if failure == Inexact {
                return Err(Inexact);
            }
            Ok(())
        });
        assert_eq!(r, Err(failure));
    }
    Ok(())
}

#[test]
fn beyond_old_component_and_precision_limits() -> Test {
    // 1,050 components (> 1,024): y_i' = i + 1, y_i(0) = 0 -> y_i(1) = i + 1.
    let n = Options::MAX_COMPONENTS + 26;
    let initial = vec![D::ZERO; n];
    let r = solve_rk78(D::ZERO, D::ONE, &initial, &options(), |_, _, _, out| {
        for (i, slot) in out.iter_mut().enumerate() {
            *slot = D::from(i + 1);
        }
        Ok(())
    })?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state.len(), n);
    for (i, y) in r.state.iter().enumerate() {
        assert_eq!(*y, D::from(i + 1));
    }

    // 4,200 significant digits (> 4,096): y' = 1, y(0) = 1/3 -> y(1) = 4/3.
    let mut hi_cx = Context::new(4200)?;
    let third = hi_cx.div(&D::ONE, &D::from(3));
    let hi_opts = Options {
        precision: 4200,
        ..options()
    };
    let r = solve_rk78(D::ZERO, D::ONE, &[third], &hi_opts, |_, _, _, out| {
        out.fill(D::ONE);
        Ok(())
    })?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state[0].precision(), 4200);
    assert!((&r.state[0] * D::from(3) - D::from(4)).abs() <= D::new(1, 4198));
    Ok(())
}
