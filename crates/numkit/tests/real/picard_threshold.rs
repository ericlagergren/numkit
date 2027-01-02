//! Threshold decisions and retained physical time bounds.
use numkit::{
    Context, Decimal as D,
    real::{
        Bounds, RealError,
        picard::{
            Field, PolynomialOptions, Threshold,
            ThresholdOutcome::{Absent, Unique, Unresolved},
            ThresholdReport, ThresholdStop as Stop, locate_threshold,
        },
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}
fn query(level: impl Into<D>) -> Threshold {
    Threshold {
        options: PolynomialOptions {
            precision: 16,
            depth: 0,
        },
        component: 0,
        level: level.into(),
        target: D::ZERO,
        max_iterations: 32,
    }
}
fn fixed(slope: i32) -> Result<Field<1>, RealError> {
    Ok(Field {
        value: [point(slope)?],
        time: [point(0)?],
        jacobian: [[point(0)?]],
    })
}
fn family(q: &Threshold) -> Result<ThresholdReport<1>, RealError> {
    // y′=1, y(0) in [−0.2,0.2]. Each realization hits y=1 at
    // exactly one t in [0.8,1.2], with both endpoints attainable.
    locate_threshold(
        &[span(D::new(-2, 1), D::new(2, 1))?],
        &[span(-1, 3)?],
        &D::ZERO,
        &D::from(2),
        &[&[D::from(2), D::ZERO]],
        q,
        |_, _, _| fixed(1),
    )
}

#[test]
fn uncertain_occurrence_is_distinct_from_uncertain_time() -> Test {
    assert_eq!(family(&query(D::new(1, 1)))?.outcome, Unresolved);
    assert_eq!(family(&query(D::from(2)))?.outcome, Unresolved);
    assert_eq!(family(&query(-1))?.outcome, Absent);
    let r = family(&query(1))?;
    assert_eq!(r.evaluations, r.validation.evaluations + 1);
    assert_eq!(
        r.outcome,
        Unique {
            time: span(D::new(8, 1), D::new(12, 1))?,
            iterations: 2,
            stop: Stop::Stalled
        }
    );
    let mut goal = query(1);
    goal.target = D::new(4, 1);
    let r = family(&goal)?;
    assert_eq!(
        r.outcome,
        Unique {
            time: span(D::new(8, 1), D::new(12, 1))?,
            iterations: 1,
            stop: Stop::Target
        }
    );

    // Equality for one member at the initial or terminal time.
    for (level, endpoint) in [(D::new(2, 1), D::ZERO), (D::new(18, 1), D::from(2))] {
        let Unique { time, .. } = family(&query(level))?.outcome else {
            panic!()
        };
        assert!(time.contains(endpoint));
    }
    Ok(())
}

#[test]
fn forward_backward_and_velocity_signs() -> Test {
    for (a, b) in [(-2, 2), (2, -2)] {
        for sign in [1, -1] {
            let p = [D::from((b - a) * sign), D::from(a * sign)];
            for root in [a, b, 1] {
                let r = locate_threshold(
                    &[point(a * sign)?],
                    &[span(-2, 2)?],
                    &D::from(a),
                    &D::from(b),
                    &[&p],
                    &query(root * sign),
                    |_, _, _| fixed(sign),
                )?;
                assert_eq!(
                    r.outcome,
                    Unique {
                        time: point(root)?,
                        iterations: usize::from(root == 1),
                        stop: Stop::Target
                    }
                );
            }
        }
    }
    Ok(())
}

#[test]
fn candidate_too_loose_for_terminal_side_still_proves_initial_contact() -> Test {
    let a = "1000000000000000000000000001".parse::<D>()?;
    let b = &a + D::ONE;
    // P=0, y′=1, radius 1. The opposite endpoint spans [−1,1].
    let run = |level| {
        locate_threshold(
            &[point(0)?],
            &[span(-1, 1)?],
            &a,
            &b,
            &[&[]],
            &query(level),
            |_, _, _| fixed(1),
        )
    };
    let r = run(D::ZERO)?;
    assert_eq!(r.validation.endpoint, [span(-1, 1)?]);
    assert_eq!(
        r.outcome,
        Unique {
            time: point(a.clone())?,
            iterations: 0,
            stop: Stop::Target
        }
    );
    assert_eq!(run(D::new(-5, 1))?.outcome, Absent);
    Ok(())
}

#[test]
fn narrow_a_quadratic_even_at_high_lipschitz_bound() -> Test {
    // x=t+t²/2 crosses 9/32 at 1/4. The second coordinate y′=2048y
    // has the exact zero trajectory, so no exponential is needed.
    for reverse in [false, true] {
        let (a, b, x0, p) = if reverse {
            (
                D::ONE,
                D::ZERO,
                D::new(15, 1),
                [D::new(5, 1), D::from(-2), D::new(15, 1)],
            )
        } else {
            (D::ZERO, D::ONE, D::ZERO, [D::new(5, 1), D::ONE, D::ZERO])
        };
        let mut previous = span(0, 1)?;
        for budget in [0, 1, 5, 64] {
            let mut goal = query(D::new(28125, 5));
            goal.target = D::new(1, 10);
            goal.max_iterations = budget;
            let r = locate_threshold(
                &[point(x0.clone())?, point(0)?],
                &[span(-1, 2)?, point(0)?],
                &a,
                &b,
                &[&p, &[]],
                &goal,
                |t, [_, y], mut cx| {
                    Ok(Field {
                        value: [
                            t.add_with(&point(1)?, &mut cx)?,
                            y.mul_with(&point(2048)?, &mut cx)?,
                        ],
                        time: [point(1)?, point(0)?],
                        jacobian: [[point(0)?, point(0)?], [point(0)?, point(2048)?]],
                    })
                },
            )?;
            assert_eq!(r.validation.lipschitz, D::from(2048));
            let Unique {
                time,
                iterations,
                stop,
            } = r.outcome
            else {
                panic!()
            };
            assert!(time.contains(D::new(25, 2)));
            assert!(previous.encloses(time.clone()));
            if budget == 64 {
                assert_eq!(stop, Stop::Target);
                assert!(time.width_with(&mut Context::new(16)?)? <= goal.target);
            } else {
                assert_eq!((iterations, stop), (budget, Stop::Budget));
            }
            previous = time;
        }
    }
    Ok(())
}

#[test]
fn no_representable_midpoint_keeps_the_last_bracket() -> Test {
    let mut goal = query(1);
    goal.options.precision = 4;
    let r = locate_threshold(
        &[point(0)?],
        &[span(0, 3)?],
        &D::ZERO,
        &D::ONE,
        &[&[D::from(3), D::ZERO]],
        &goal,
        |_, _, _| fixed(3),
    )?;
    let Unique { time, stop, .. } = r.outcome else {
        panic!()
    };
    assert_eq!(stop, Stop::Stalled);
    assert_eq!(time, span(D::new(3333, 4), D::new(3334, 4))?);
    Ok(())
}

#[test]
fn tangencies_multiple_contacts_and_exclusion() -> Test {
    // y=t² on [−1,1]. At level 0 the curve is tangent. At level
    // 1/4 there are two crossings. Neither is certified unique.
    let run = |level| {
        locate_threshold(
            &[point(1)?],
            &[span(-4, 4)?],
            &-D::ONE,
            &D::ONE,
            &[&[D::from(4), D::from(-4), D::ONE]],
            &query(level),
            |t, _, mut cx| {
                Ok(Field {
                    value: [t.add_with(t, &mut cx)?],
                    time: [point(2)?],
                    jacobian: [[point(0)?]],
                })
            },
        )
    };
    for level in [D::ZERO, D::new(25, 2)] {
        assert_eq!(run(level)?.outcome, Unresolved);
    }
    let absent = run(D::from(5))?;
    assert_eq!(absent.outcome, Absent);
    assert_eq!(absent.evaluations, absent.validation.evaluations);
    Ok(())
}

#[test]
fn equal_times_inspect_the_exact_coordinate_without_callbacks() -> Test {
    let a = "1.2345678901234567890123456789".parse::<D>()?;
    let mut goal = query(1);
    goal.component = 1;
    let run = |y| {
        let initial = [point(0)?, y];
        locate_threshold(
            &initial,
            &initial,
            &a,
            &a,
            &[&[], &[]],
            &goal,
            |_, _, _| panic!(),
        )
    };
    let r = run(point(1)?)?;
    assert_eq!(r.evaluations, 0);
    assert_eq!(
        r.outcome,
        Unique {
            time: point(a.clone())?,
            iterations: 0,
            stop: Stop::Target
        }
    );
    assert_eq!(run(span(0, 1)?)?.outcome, Unresolved);
    assert_eq!(run(point(0)?)?.outcome, Absent);
    Ok(())
}

#[test]
fn callback_errors_and_contradictions_are_propagated() -> Test {
    for failure in [Some(RealError::Limit), None] {
        let mut calls = 0;
        let r = locate_threshold(
            &[point(0)?],
            &[span(0, 2)?],
            &D::ZERO,
            &D::ONE,
            &[&[D::ONE, D::ZERO]],
            &query(D::new(5, 1)),
            |_, _, _| {
                calls += 1;
                if calls == 4 {
                    if let Some(error) = failure {
                        return Err(error);
                    }
                    return fixed(-1);
                }
                fixed(1)
            },
        );
        assert_eq!(calls, 4);
        assert_eq!(r, Err(failure.unwrap_or(RealError::Domain)));
    }
    // No validated trajectory, even though level 5 is outside the tube.
    let result = locate_threshold(
        &[point(0)?],
        &[point(0)?],
        &D::ZERO,
        &D::ONE,
        &[&[]],
        &query(5),
        |_, _, _| fixed(1),
    );
    assert_eq!(result, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn invalid_query_and_work_limits() -> Test {
    let mut goal = query(1);
    goal.max_iterations = usize::MAX;
    assert_eq!(family(&goal)?.outcome, family(&query(1))?.outcome);
    goal.component = 1;
    assert_eq!(family(&goal), Err(RealError::Domain));
    goal.component = 0;
    goal.target = -D::ONE;
    assert_eq!(family(&goal), Err(RealError::Domain));
    goal.target = D::ZERO;
    goal.level = D::NAN;
    assert_eq!(family(&goal), Err(RealError::Domain));
    goal.level = "1".repeat(4097).parse()?;
    assert_eq!(family(&goal)?.outcome, Absent);
    Ok(())
}

#[test]
fn empty_axes_and_large_dimension_threshold_localization() -> Test {
    // Empty axes fail before field storage.
    let empty_result = locate_threshold(
        &[],
        &[],
        &D::ZERO,
        &D::ONE,
        &[],
        &query(0),
        |_, _, _| unreachable!(),
    );
    assert_eq!(empty_result, Err(RealError::Limit));

    // Equal-time threshold check with 256 coordinates needs no field storage or stack blowup.
    const N: usize = 256;
    let zero = point(0)?;
    let initial = core::array::from_fn::<_, N, _>(|_| zero.clone());
    let mut q256 = query(0);
    q256.component = 255;
    let r256 = locate_threshold(
        &initial,
        &initial,
        &D::ZERO,
        &D::ZERO,
        &[&[]; N],
        &q256,
        |_, _, _| unreachable!(),
    )?;
    assert_eq!(
        r256.outcome,
        Unique {
            time: point(0)?,
            iterations: 0,
            stop: Stop::Target
        }
    );

    // 9 coordinates: locate threshold on the 9th coordinate (index 8).
    let one = point(1)?;
    let initial9: [Bounds; 9] = core::array::from_fn(|_| zero.clone());
    let tube9: [Bounds; 9] = core::array::from_fn(|_| span(0, 2).expect("span"));
    let line9 = [D::from(2), D::ZERO];
    let coeffs9: [&[D]; 9] = core::array::from_fn(|i| {
        if i == 8 {
            line9.as_slice()
        } else {
            [].as_slice()
        }
    });
    let mut q9 = query(1);
    q9.component = 8;
    let r9 = locate_threshold(
        &initial9,
        &tube9,
        &D::ZERO,
        &D::from(2),
        &coeffs9,
        &q9,
        |_, _, _| {
            let mut value = core::array::from_fn(|_| zero.clone());
            value[8] = one.clone();
            Ok(Field {
                value,
                time: core::array::from_fn(|_| zero.clone()),
                jacobian: core::array::from_fn(|_| core::array::from_fn(|_| zero.clone())),
            })
        },
    )?;
    assert_eq!(
        r9.outcome,
        Unique {
            time: point(1)?,
            iterations: 1,
            stop: Stop::Target
        }
    );
    Ok(())
}
