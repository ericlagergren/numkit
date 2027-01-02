//! Accepted prefixes and discarded trials in adaptive Picard integration.
use numkit::{
    Context, ConversionError, Decimal as D, Status,
    real::{
        Bounds, RealError,
        picard::{Adaptive, AdaptiveStop as Stop, Field, integrate},
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}
fn limits(max_trials: usize) -> Adaptive {
    Adaptive {
        precision: 16,
        refinements: 0,
        max_trials,
    }
}
fn constant(_: &Bounds, _: &[Bounds; 1], _: Context) -> Result<Field<1>, RealError> {
    Ok(Field {
        value: [point(1)?],
        time: [point(0)?],
        jacobian: [[point(0)?]],
    })
}

#[test]
fn prefix_and_exact_cut_sequence_in_both_directions() -> Test {
    // y′=t with y(−1)=y(1)=0 and interior minimum −1/2 at zero.
    let cuts = [(-2, 2), (-2, 0), (-2, -1), (-1, 0), (0, 2), (0, 1), (1, 2)];
    let ends = [-2, -2, -2, -1, 0, 0, 1, 2];
    for sign in [1, -1] {
        let time = |k| D::new(i128::from(sign * k * 5), 1);
        let value = |t: &D| (t * t - D::ONE) * D::new(5, 1);
        for (budget, &end) in ends.iter().enumerate() {
            let mut seen = Vec::new();
            let r = integrate(
                &[point(0)?],
                &time(-2),
                &time(2),
                limits(budget),
                |a, b, initial, mut cx| {
                    assert_eq!(cx.precision(), 32);
                    assert_eq!(cx.status(), Status::EMPTY);
                    cx.raise(Status::INEXACT);
                    assert_eq!(initial, &[point(value(a))?]);
                    seen.push((a.clone(), b.clone()));
                    if (b - a).abs() > D::new(5, 1) {
                        return Err(RealError::Unresolved);
                    }
                    Ok([span(-10, 10)?])
                },
                |t, _, cx| {
                    assert_eq!(cx.status(), Status::EMPTY);
                    Ok(Field {
                        value: [t.clone()],
                        time: [point(1)?],
                        jacobian: [[point(0)?]],
                    })
                },
            )?;
            let expected = cuts
                .iter()
                .take(budget)
                .map(|&(a, b)| (time(a), time(b)))
                .collect::<Vec<_>>();
            assert_eq!(seen, expected);
            assert_eq!(r.time, time(end));
            assert_eq!(r.endpoint, [point(value(&r.time))?]);
            assert_eq!(r.accepted + r.rejected, budget);
            assert_eq!(r.evaluations, 2 * r.accepted);
            assert_eq!(
                r.stop,
                if budget == 7 {
                    Stop::Reached
                } else {
                    Stop::Budget
                }
            );
            assert!(r.path[0].contains(D::ZERO));
            if end >= 0 {
                assert!(r.path[0].contains(D::new(-5, 1)));
            }
        }
    }
    Ok(())
}

#[test]
fn contraction_rejection_then_successful_half_steps() -> Test {
    // y′=y/2 and deliberately loose J in [0,1]. The full step
    // satisfies the tube inclusion but cannot prove q<1.
    let mut cx = Context::new(45)?;
    for sign in [1, -1] {
        let t = D::from(sign);
        let r = integrate(
            &[point(1)?],
            &D::ZERO,
            &t,
            limits(3),
            |_, _, _, _| Ok([span(-8, 8)?]),
            |_, [x], mut work| {
                Ok(Field {
                    value: [x.div_with(&point(2)?, &mut work)?],
                    time: [point(0)?],
                    jacobian: [[span(0, 1)?]],
                })
            },
        )?;
        assert_eq!(
            (r.stop, r.accepted, r.rejected, r.evaluations),
            (Stop::Reached, 2, 1, 5)
        );
        assert!(
            r.endpoint[0].encloses(point(t)?.div_with(&point(2)?, &mut cx)?.exp_with(&mut cx)?)
        );
    }
    Ok(())
}

#[test]
fn growth_and_singular_horizon_only_certify_the_accepted_prefix() -> Test {
    // y′=y² and y(0)=1. A fixed tube [0,2] can never certify beyond
    // t=1/2. The actual solution blows up at t=1.
    for (to, stop) in [(D::new(4, 1), Stop::Reached), (D::ONE, Stop::Budget)] {
        let mut controls = limits(16);
        controls.refinements = 4;
        let r = integrate(
            &[point(1)?],
            &D::ZERO,
            &to,
            controls,
            |_, _, _, _| Ok([span(0, 2)?]),
            |_, [x], mut cx| {
                Ok(Field {
                    value: [x.square_with(&mut cx)?],
                    time: [point(0)?],
                    jacobian: [[x.add_with(x, &mut cx)?]],
                })
            },
        )?;
        assert_eq!(r.stop, stop);
        assert!(r.time > D::ZERO && r.time <= D::new(5, 1));
        assert!(r.accepted > 0 && r.rejected > 0);
        assert!(r.path[0].encloses(r.endpoint[0].clone()));
        if stop == Stop::Budget {
            assert_eq!(r.accepted + r.rejected, 16);
            assert!(r.time < to);
        }
        let (a, b) = r.endpoint[0].as_bounds();
        let denominator = D::ONE - &r.time;
        assert!(a * &denominator <= D::ONE && b * &denominator >= D::ONE);
    }
    Ok(())
}

#[test]
fn rejected_late_refinement_contributes_no_state() -> Test {
    for budget in 1..=3 {
        let mut controls = limits(budget);
        controls.refinements = 1;
        let mut calls = 0;
        let r = integrate(
            &[point(0)?],
            &D::ZERO,
            &D::ONE,
            controls,
            |_, _, _, _| Ok([span(0, 1)?]),
            |t, x, cx| {
                calls += 1;
                if calls == 3 {
                    return Err(RealError::Unresolved);
                }
                constant(t, x, cx)
            },
        )?;
        let end = D::new((budget as i128 - 1) * 5, 1);
        assert_eq!((r.accepted, r.rejected), (budget - 1, 1));
        assert_eq!((r.evaluations, calls), (budget * 3, budget * 3));
        assert_eq!(r.endpoint, [point(end.clone())?]);
        assert_eq!(r.path, [span(0, end)?]);
        assert_eq!(
            r.stop,
            if budget == 3 {
                Stop::Reached
            } else {
                Stop::Budget
            }
        );
    }
    Ok(())
}

#[test]
fn precision_stall_retains_earlier_success() -> Test {
    // At p+16=17 the first cut rounds to a+100. The next attempted
    // midpoint of [a+100,a+150] rounds to its starting point.
    let a = D::from(1_000_000_000_000_000_000i128);
    let b = &a + D::from(150);
    let cut = &a + D::from(100);
    for budget in [3, 4] {
        let mut controls = limits(budget);
        controls.precision = 1;
        let r = integrate(
            &[point(0)?],
            &a,
            &b,
            controls,
            |_, end, _, _| {
                if end == &b {
                    Err(RealError::Unresolved)
                } else {
                    Ok([span(0, 100)?])
                }
            },
            constant,
        )?;
        assert_eq!(r.time, cut);
        assert_eq!(r.endpoint, [point(100)?]);
        assert_eq!((r.accepted, r.rejected, r.evaluations), (1, 2, 2));
        assert_eq!(
            r.stop,
            if budget == 3 {
                Stop::Budget
            } else {
                Stop::Stalled
            }
        );
    }
    Ok(())
}

#[test]
fn fixed_parameter_dependencies_can_be_lost_between_steps() -> Test {
    // y′=a t, a in [1,2] fixed. Every trajectory returns to 0.
    // After a split at t=0 the endpoint box loses its dependence on a.
    let r = integrate(
        &[point(0)?],
        &-D::ONE,
        &D::ONE,
        limits(3),
        |a, b, _, _| {
            if a < &D::ZERO && b > &D::ZERO {
                Err(RealError::Unresolved)
            } else {
                Ok([span(-4, 4)?])
            }
        },
        |t, _, mut cx| {
            let a = span(1, 2)?;
            Ok(Field {
                value: [a.mul_with(t, &mut cx)?],
                time: [a],
                jacobian: [[point(0)?]],
            })
        },
    )?;
    assert_eq!(r.stop, Stop::Reached);
    assert!(r.endpoint[0].contains_zero());
    assert!(!r.endpoint[0].is_singleton());
    assert!(r.path[0].encloses(span(-1, 0)?));
    Ok(())
}

#[test]
fn failure_types_other_than_uncertainty_propagate_after_progress() -> Test {
    for error in [
        RealError::Limit,
        RealError::Domain,
        RealError::Arithmetic(ConversionError::Range),
    ] {
        let mut calls = 0;
        let failure = integrate(
            &[point(0)?],
            &D::ZERO,
            &D::ONE,
            limits(16),
            |_, _, state, _| {
                calls += 1;
                match calls {
                    1 => Err(RealError::Unresolved),
                    2 => Ok([span(0, 1)?]),
                    _ => {
                        assert_eq!(state, &[point(D::new(5, 1))?]);
                        Err(error)
                    }
                }
            },
            constant,
        );
        assert_eq!(failure, Err(error));
        assert_eq!(calls, 3);
    }
    let wrong = integrate(
        &[point(0)?],
        &D::ZERO,
        &D::ONE,
        limits(16),
        |_, _, _, _| Ok([point(1)?]),
        constant,
    );
    assert_eq!(wrong, Err(RealError::Domain));
    Ok(())
}

#[test]
fn empty_prefix_and_full_depth_limit() -> Test {
    let initial = [point(D::new(123456789, 5))?];
    let mut controls = limits(0);
    controls.precision = 1;
    let mut calls = 0;
    let mut run = |end: &D, c| {
        integrate(
            &initial,
            &D::ZERO,
            end,
            c,
            |_, _, _, _| {
                calls += 1;
                Err(RealError::Unresolved)
            },
            constant,
        )
    };
    let exact = run(&-D::ZERO, controls)?;
    assert_eq!(exact.stop, Stop::Reached);
    assert_eq!(exact.path, initial);
    let empty = run(&D::ONE, controls)?;
    assert_eq!(empty.stop, Stop::Budget);
    assert_eq!(empty.endpoint, initial);
    controls.max_trials = 257;
    let full = run(&D::ONE, controls)?;
    assert_eq!(
        (full.stop, full.rejected, full.accepted, full.evaluations),
        (Stop::Budget, 257, 0, 0)
    );
    assert_eq!(calls, 257);
    assert_eq!(full.time, D::ZERO);
    assert_eq!(full.path, initial);
    Ok(())
}

#[test]
fn large_trial_and_refinement_budgets_count_actual_evaluations() -> Test {
    let mut controls = limits(usize::MAX);
    controls.refinements = usize::MAX - 2;
    let r = integrate(
        &[point(0)?],
        &D::ZERO,
        &D::ONE,
        controls,
        |_, _, _, _| Ok([span(0, 1)?]),
        constant,
    )?;
    assert_eq!((r.stop, r.accepted, r.evaluations), (Stop::Reached, 1, 3));
    assert_eq!(r.endpoint, [point(1)?]);
    Ok(())
}

#[test]
fn invalid_controls_precede_zero_duration_or_zero_budget() -> Test {
    for (precision, refinements, max_trials) in
        [(0, 0, 0), (usize::MAX, 0, 1), (1, usize::MAX - 1, 0)]
    {
        let r = integrate(
            &[point(0)?],
            &D::ZERO,
            &D::ZERO,
            Adaptive {
                precision,
                refinements,
                max_trials,
            },
            |_, _, _, _| Err(RealError::Domain),
            constant,
        );
        assert_eq!(r, Err(RealError::Limit));
    }
    assert_eq!(
        integrate(
            &[point(0)?],
            &D::ZERO,
            &D::NAN,
            limits(0),
            |_, _, _, _| Err(RealError::Limit),
            constant
        ),
        Err(RealError::Domain)
    );
    Ok(())
}

#[test]
fn nine_coordinate_adaptive_bisection_and_enclosure() -> Test {
    // 9 coordinates: y'ᵢ = yᵢ / 2 with loose Jᵢᵢ in [0, 1].
    // Full step [0, 1] fails contraction (q=1); bisection into [0, 0.5] and [0.5, 1] succeeds.
    let zero = point(0)?;
    let one = point(1)?;
    let initial: [Bounds; 9] = core::array::from_fn(|_| one.clone());
    let r = integrate(
        &initial,
        &D::ZERO,
        &D::ONE,
        limits(3),
        |_, _, _, _| Ok(core::array::from_fn(|_| span(0, 8).expect("valid span"))),
        |_, y, mut cx| {
            let two = point(2)?;
            let mut value = Vec::with_capacity(9);
            for yi in y {
                value.push(yi.div_with(&two, &mut cx)?);
            }
            let value: [Bounds; 9] = value.try_into().map_err(|_| RealError::Domain)?;
            let time = core::array::from_fn(|_| zero.clone());
            let jacobian = core::array::from_fn(|i| {
                core::array::from_fn(|j| {
                    if i == j {
                        span(0, 1).expect("valid span")
                    } else {
                        zero.clone()
                    }
                })
            });
            Ok(Field {
                value,
                time,
                jacobian,
            })
        },
    )?;
    assert_eq!((r.stop, r.accepted, r.rejected), (Stop::Reached, 2, 1));
    let mut cx = Context::new(45)?;
    let expected = point(D::new(5, 1))?.exp_with(&mut cx)?;
    for (end, path) in r.endpoint.iter().zip(&r.path) {
        assert!(end.encloses(expected.clone()));
        assert!(path.encloses(one.clone()));
        assert!(path.encloses(end.clone()));
    }
    Ok(())
}
