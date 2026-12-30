//! Known solutions and work accounting for adaptive decimal integration.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    ode::{Options, Stop, solve},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn controls() -> Options {
    Options {
        precision: 32,
        initial_step: D::ONE,
        absolute_tolerance: D::new(1, 8),
        relative_tolerance: D::new(1, 8),
        max_attempts: 2000,
    }
}

// y' = 3t². The third-order formula integrates the polynomial exactly.
// The second-order result is larger by h³/8 on a forward step.
fn cubic(cx: &mut Context, t: &D, _: &[D], out: &mut [D]) -> Result<(), ConversionError> {
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(cx.rounding, Rounding::HalfEven);
    let square = cx.mul(t, t);
    out.fill(cx.mul(&square, &D::from(3)));
    cx.rounding = Rounding::Floor;
    cx.raise(Status::INEXACT);
    Ok(())
}

#[test]
fn error_estimates_rejections_and_budget() -> Test {
    let mut options = Options {
        absolute_tolerance: D::new(1, 1),
        relative_tolerance: D::ZERO,
        ..controls()
    };
    for limit in 0..=3 {
        options.max_attempts = limit;
        let mut calls = 0;
        let r = solve(D::ZERO, D::ONE, &[D::ZERO], &options, |cx, t, y, out| {
            calls += 1;
            assert_eq!(cx.precision(), 32);
            cubic(cx, t, y, out)
        })?;
        assert_eq!(
            r.stop,
            if limit == 3 {
                Stop::Reached
            } else {
                Stop::Limit
            }
        );
        assert_eq!(calls, r.evaluations);
        assert_eq!(calls, if limit == 0 { 0 } else { 1 + 3 * limit });
        assert_eq!(r.rejected, limit.min(1));
        assert_eq!(r.accepted, limit.saturating_sub(1));
        let t = D::new(5 * i128::from(r.accepted), 1);
        assert_eq!(r.time, t);
        assert_eq!(r.state, [&t * &t * &t]);
        if limit == 0 {
            assert!(r.last.is_none());
        } else {
            let trial = r.last.ok_or("missing estimate")?;
            if limit == 1 {
                assert_eq!(trial.step, D::ONE);
                assert_eq!(trial.errors, [D::new(125, 3)]);
                assert_eq!(trial.ratio, D::new(125, 2));
            } else {
                assert_eq!(trial.step, D::new(5, 1));
                assert_eq!(trial.errors, [D::new(15625, 6)]);
                assert_eq!(trial.ratio, D::new(15625, 5));
            }
        }
    }
    Ok(())
}

#[test]
fn max_ratio_uses_each_component_scale() -> Test {
    let mut options = Options {
        absolute_tolerance: D::new(1, 3),
        relative_tolerance: D::new(1, 2),
        max_attempts: 1,
        ..controls()
    };
    let large = D::from(1000);
    let r = solve(
        D::ZERO,
        D::ONE,
        core::slice::from_ref(&large),
        &options,
        cubic,
    )?;
    assert_eq!(r.stop, Stop::Reached);
    let r = solve(D::ZERO, D::ONE, &[large, D::ZERO], &options, cubic)?;
    assert_eq!((r.stop, r.rejected, r.accepted), (Stop::Limit, 1, 0));
    options.absolute_tolerance = D::new(125, 3);
    options.relative_tolerance = D::ZERO;
    let r = solve(D::ZERO, D::ONE, &[D::ZERO], &options, cubic)?;
    assert_eq!(r.stop, Stop::Reached);
    assert_eq!(r.last.ok_or("missing trial")?.ratio, D::ONE);
    Ok(())
}

#[test]
fn exponential_convergence() -> Test {
    // Python decimal at 44 digits, Decimal(1).exp().
    let e = "2.7182818284590452353602874713526624977572471".parse::<D>()?;
    let exponential = |places| {
        let options = Options {
            absolute_tolerance: D::new(1, places),
            relative_tolerance: D::ZERO,
            ..controls()
        };
        solve(D::ZERO, D::ONE, &[D::ONE], &options, |_, _, y, out| {
            out.clone_from_slice(y);
            Ok(())
        })
    };
    let coarse = exponential(4)?;
    let fine = exponential(8)?;
    assert_eq!((coarse.stop, fine.stop), (Stop::Reached, Stop::Reached));
    assert!(fine.accepted > coarse.accepted && fine.rejected > 0);
    let error = (&fine.state[0] - &e).abs();
    assert!(error < (&coarse.state[0] - &e).abs());
    assert!(error < D::new(1, 6), "{error}");
    assert_eq!(fine.evaluations, 1 + 3 * (fine.accepted + fine.rejected));
    assert!(fine.last.ok_or("missing trial")?.ratio <= D::ONE);
    Ok(())
}

#[test]
fn oscillator_in_both_directions() -> Test {
    // Forty terms of the alternating 1/(2i)! and 1/(2i+1)! series,
    // summed with Python decimal at 44 digits.
    let cos = "0.54030230586813971740093660744297660373231041".parse::<D>()?;
    let sin = "0.84147098480789650665250232163029899962256304".parse::<D>()?;
    for end in [D::ONE, -D::ONE] {
        let r = solve(
            D::ZERO,
            end.clone(),
            &[D::ONE, D::ZERO],
            &controls(),
            |_, t, y, out| {
                assert!(t.abs() <= D::ONE);
                out[0] = y[1].clone();
                out[1] = -&y[0];
                Ok(())
            },
        )?;
        assert_eq!(r.time, end);
        assert_eq!(r.stop, Stop::Reached);
        assert!((&r.state[0] - &cos).abs() < D::new(1, 6));
        assert!((&r.state[1] + &end * &sin).abs() < D::new(1, 6));
        let trial = r.last.ok_or("missing trial")?;
        assert_eq!(trial.step.is_sign_negative(), end.is_sign_negative());
        assert_eq!(trial.errors.len(), 2);
    }
    Ok(())
}

#[test]
fn grow_clip_and_empty_span() -> Test {
    let options = Options {
        initial_step: D::new(1, 1),
        ..controls()
    };
    let mut times = Vec::new();
    let r = solve(
        D::ZERO,
        D::new(65, 2),
        &[D::from(19)],
        &options,
        |_, t, _, out| {
            times.push(t.clone());
            out.fill(D::ZERO);
            Ok(())
        },
    )?;
    assert_eq!((r.accepted, r.rejected, r.evaluations), (3, 0, 10));
    assert_eq!(r.state, [D::from(19)]);
    assert_eq!(r.last.ok_or("missing trial")?.step, D::new(35, 2));
    assert_eq!(times.last(), Some(&r.time));
    assert!(times.windows(2).all(|w| w[0] < w[1]));
    let r = solve(D::ONE, D::ONE, &[D::from(19)], &options, |_, _, _, _| {
        Err(ConversionError::Invalid)
    })?;
    assert_eq!((r.stop, r.evaluations), (Stop::Reached, 0));
    assert_eq!(r.state, [D::from(19)]);
    Ok(())
}

#[test]
fn resolution_stops_without_a_false_endpoint() -> Test {
    let options = Options {
        precision: 3,
        ..controls()
    };
    let constant = |_: &mut Context, _: &D, _: &[D], out: &mut [D]| {
        out.fill(D::ONE);
        Ok(())
    };
    let r = solve(D::from(1000), D::from(1001), &[D::ZERO], &options, constant)?;
    assert_eq!((r.stop, r.evaluations), (Stop::Resolution, 0));
    assert_eq!(r.time, D::from(1000));
    let r = solve(D::ZERO, D::ONE, &[D::from(1000)], &options, constant)?;
    assert_eq!((r.stop, r.evaluations), (Stop::Resolution, 4));
    assert_eq!((r.accepted, r.rejected), (0, 1));
    assert_eq!(r.time, D::ZERO);
    assert_eq!(r.state, [D::from(1000)]);
    Ok(())
}

#[test]
fn invalid_input_limits_and_callback_errors() {
    use ConversionError::{Inexact, Invalid, NonFinite, Range};

    let checked =
        |opts: Options, y: &[D]| solve(D::ZERO, D::ONE, y, &opts, |_, _, _, _| Err(Inexact));
    assert_eq!(checked(controls(), &[]), Err(Invalid));
    assert_eq!(checked(controls(), &[D::NAN]), Err(NonFinite));
    let large = Options {
        max_attempts: u32::MAX,
        ..controls()
    };
    assert_eq!(checked(large, &[D::ZERO]), Err(Inexact));
    let bad = [
        (
            Options {
                precision: 0,
                ..controls()
            },
            Range,
        ),
        (
            Options {
                precision: Context::MAX_PRECISION + 1,
                ..controls()
            },
            Range,
        ),
        (
            Options {
                initial_step: D::ZERO,
                ..controls()
            },
            Invalid,
        ),
        (
            Options {
                initial_step: -D::ONE,
                ..controls()
            },
            Invalid,
        ),
        (
            Options {
                relative_tolerance: -D::ONE,
                ..controls()
            },
            Invalid,
        ),
        (
            Options {
                absolute_tolerance: D::ZERO,
                ..controls()
            },
            Invalid,
        ),
        (
            Options {
                absolute_tolerance: D::INFINITY,
                ..controls()
            },
            NonFinite,
        ),
    ];
    for (opts, reason) in bad {
        assert_eq!(checked(opts, &[D::ZERO]), Err(reason));
    }
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        checked(
            Options {
                precision: Context::MAX_PRECISION,
                ..controls()
            },
            &[D::ZERO]
        ),
        Err(Range)
    );
    assert_eq!(checked(controls(), &[D::ZERO]), Err(Inexact));
    let initial = [D::ZERO, D::ZERO];
    let result = solve(D::ZERO, D::ONE, &initial, &controls(), |_, _, _, out| {
        out[0] = D::ONE;
        Ok(())
    });
    assert_eq!(result, Err(NonFinite));
    let result = solve(D::ZERO, D::ONE, &initial, &controls(), |cx, _, _, out| {
        out.fill(D::ZERO);
        cx.raise(Status::UNDERFLOW);
        Ok(())
    });
    assert_eq!(result, Err(Range));
}

#[test]
fn beyond_old_component_and_digit_limits() -> Test {
    // 1,050 components (> 1,024): y_i' = 3 t^2, y_i(0) = i -> y_i(1) = i + 1.
    let n = Options::MAX_COMPONENTS + 26;
    let initial: Vec<D> = (0..n).map(D::from).collect();
    let opts = Options {
        absolute_tolerance: D::ONE,
        relative_tolerance: D::ZERO,
        ..controls()
    };
    let r = solve(D::ZERO, D::ONE, &initial, &opts, cubic)?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state.len(), n);
    for (i, y) in r.state.iter().enumerate() {
        assert_eq!(*y, D::from(i + 1));
    }

    // 4,200 significant digits (> 4,096): y' = 3 t^2, y(0) = 1/3 -> y(1) = 4/3.
    let mut hi_cx = Context::new(4200)?;
    let third = hi_cx.div(&D::ONE, &D::from(3));
    let hi_opts = Options {
        precision: 4200,
        absolute_tolerance: D::ONE,
        relative_tolerance: D::ZERO,
        ..controls()
    };
    let r = solve(D::ZERO, D::ONE, &[third], &hi_opts, cubic)?;
    assert_eq!((r.stop, r.accepted), (Stop::Reached, 1));
    assert_eq!(r.state[0].precision(), 4200);
    assert!((&r.state[0] * D::from(3) - D::from(4)).abs() <= D::new(1, 4198));
    Ok(())
}
