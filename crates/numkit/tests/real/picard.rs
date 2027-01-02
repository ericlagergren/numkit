//! Conditional existence, uniqueness and nested path bounds on one step.
use numkit::{
    Context, Decimal as D, MAX_EXPONENT, Status,
    real::{
        Bounds, RealError,
        picard::{Field, Stop, enclose_step},
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}

fn square(_: &Bounds, [y]: &[Bounds; 1], mut cx: Context) -> Result<Field<1>, RealError> {
    Ok(Field {
        value: [y.square_with(&mut cx)?],
        time: [point(0)?],
        jacobian: [[y.add_with(y, &mut cx)?]],
    })
}

fn constant(slope: D) -> Result<Field<1>, RealError> {
    Ok(Field {
        value: [point(slope)?],
        time: [point(0)?],
        jacobian: [[point(0)?]],
    })
}

#[test]
fn nonlinear_step_keeps_exact_solution_and_tightens_bounds() -> Test {
    // y(t)=1/(1−t). The first Picard image ends at 1.45, the
    // second-order bound ends at 1.335. Re-evaluation improves it.
    let initial = [point(1)?];
    let tube = [span(1, D::new(15, 1))?];
    let mut prior = tube[0].clone();
    let mut previous = prior.clone();
    let h = D::new(2, 1);
    for budget in [0, 1, 4, 12, 32] {
        let mut calls = 0;
        let mut last = tube[0].clone();
        let r = enclose_step(&initial, &tube, &D::ZERO, &h, 16, budget, |t, x, mut cx| {
            calls += 1;
            assert_eq!(cx.precision(), 32);
            assert_eq!(cx.status(), Status::EMPTY);
            if calls == 2 {
                assert_eq!(t, &point(0)?);
                assert_eq!(x, &initial);
            } else {
                assert_eq!(t, &span(0, h.clone())?);
                assert!(last.encloses(x[0].clone()));
                last = x[0].clone();
            }
            cx.raise(Status::INEXACT);
            square(t, x, cx)
        })?;
        assert_eq!((r.evaluations, r.refinements + 2), (calls, calls));
        assert!(r.refinements <= budget);
        assert_eq!(r.contraction, D::new(6, 1));
        assert!(previous.encloses(r.endpoint[0].clone()));
        assert!(prior.encloses(r.path[0].clone()));
        assert!(r.path[0].encloses(r.endpoint[0].clone()));
        assert!(r.path[0].encloses(span(1, D::new(125, 2))?));
        assert!(r.endpoint[0].contains(D::new(125, 2)));
        if budget == 0 {
            assert_eq!(r.stop, Stop::Budget);
            assert_eq!(r.endpoint[0], span(D::new(124, 2), D::new(1335, 3))?);
        } else {
            assert!(*r.endpoint[0].as_bounds().1 < D::new(1335, 3));
        }
        [prior] = r.path;
        [previous] = r.endpoint;
    }
    // Run back from y(0.2)=1.25 to the original state.
    let r = enclose_step(
        &[point(D::new(125, 2))?],
        &[span(D::new(75, 2), D::new(125, 2))?],
        &h,
        &D::ZERO,
        16,
        4,
        square,
    )?;
    assert_eq!(r.contraction, D::new(5, 1));
    assert!(r.endpoint[0].contains(D::ONE));
    assert!(r.path[0].encloses(span(1, D::new(125, 2))?));
    Ok(())
}

#[test]
fn uncertain_initial_values_are_all_covered() -> Test {
    // For initial values v from 0.9 to 1.1 the endpoint v/(1−0.1v)
    // increases from 90/91 through 110/89.
    let initial = [span(D::new(9, 1), D::new(11, 1))?];
    let r = enclose_step(
        &initial,
        &[span(0, D::new(15, 1))?],
        &D::ZERO,
        &D::new(1, 1),
        20,
        8,
        square,
    )?;
    let (lo, hi) = r.endpoint[0].as_bounds();
    assert!(lo * D::from(91) <= D::from(90));
    assert!(hi * D::from(89) >= D::from(110));
    assert!(r.path[0].encloses(initial[0].clone()));
    assert!(r.path[0].encloses(r.endpoint[0].clone()));
    Ok(())
}

#[test]
fn explicit_time_derivative_in_both_directions() -> Test {
    // y′=t has y(t)−y(a)=(t²−a²)/2, with an interior minimum at 0.
    let a = D::new(5, 1);
    let b = D::new(-25, 2);
    for (from, to, end, minimum) in [
        (&a, &b, D::new(-9375, 5), D::new(-125, 3)),
        (&b, &a, D::new(9375, 5), D::new(-3125, 5)),
    ] {
        let r = enclose_step(&[point(0)?], &[span(-1, 1)?], from, to, 16, 8, |t, _, _| {
            Ok(Field {
                value: [t.clone()],
                time: [point(1)?],
                jacobian: [[point(0)?]],
            })
        })?;
        assert_eq!(r.endpoint, [point(end)?]);
        assert!(r.path[0].contains(minimum));
        assert_eq!(
            (r.contraction, r.stop, r.refinements),
            (D::ZERO, Stop::Stable, 1)
        );
    }
    Ok(())
}

#[test]
fn coupled_acceleration_uses_jacobian_rows() -> Test {
    // x′=v, v′=2. Initial velocity −1 reaches zero at t=0.5.
    let r = enclose_step(
        &[point(0)?, point(-1)?],
        &[span(-1, 1)?, span(-1, 1)?],
        &D::ZERO,
        &D::new(5, 1),
        16,
        8,
        |_, [_, v], _| {
            Ok(Field {
                value: [v.clone(), point(2)?],
                time: [point(0)?, point(0)?],
                jacobian: [[point(0)?, point(1)?], [point(0)?, point(0)?]],
            })
        },
    )?;
    assert_eq!(r.contraction, D::new(5, 1));
    assert_eq!(r.endpoint, [point(D::new(-25, 2))?, point(0)?]);
    assert!(r.path[0].encloses(span(D::new(-25, 2), 0)?));
    assert_eq!(r.path[1], span(-1, 0)?);
    assert_eq!(r.stop, Stop::Stable);
    Ok(())
}

#[test]
fn closed_tube_and_strict_contraction_are_separate_checks() -> Test {
    let run = |upper: D| {
        enclose_step(
            &[point(0)?],
            &[span(0, upper)?],
            &D::ZERO,
            &D::new(1, 1),
            12,
            0,
            |_, _, _| constant(D::ONE),
        )
    };
    assert_eq!(run(D::new(1, 1))?.endpoint, [point(D::new(1, 1))?]);
    assert_eq!(run(D::new(99999, 6)), Err(RealError::Unresolved));
    // The constant zero solution stays in its singleton tube. The
    // infinity-norm row sum nevertheless reaches 1 at h=0.5.
    let run = |h| {
        let zero = [point(0)?, point(0)?];
        enclose_step(&zero, &zero, &D::ZERO, &h, 1, 0, |_, _, _| {
            Ok(Field {
                value: zero.clone(),
                time: zero.clone(),
                jacobian: [[point(-1)?, point(1)?], zero.clone()],
            })
        })
    };
    assert_eq!(run(D::new(5, 1)), Err(RealError::Unresolved));
    assert_eq!(run(D::new(-5, 1)), Err(RealError::Unresolved));
    let r = run(D::new(49999, 5))?;
    assert_eq!(r.contraction, D::new(99998, 5));
    Ok(())
}

#[test]
fn exact_times_preserve_tiny_differences_and_avoid_unneeded_squares() -> Test {
    let a = "1000000000000000000000000000000000000000000".parse::<D>()?;
    let b = &a + D::new(1, 1);
    let r = enclose_step(
        &[point(0)?],
        &[span(0, D::new(1, 1))?],
        &a,
        &b,
        1,
        0,
        |_, _, _| constant(D::ONE),
    )?;
    assert_eq!(r.endpoint, [point(D::new(1, 1))?]);
    // The square of h would overflow, though h f and y″ are finite.
    let e = MAX_EXPONENT / 2 + 1;
    let h = format!("1e{e}").parse::<D>()?;
    let slope = format!("1e-{e}").parse::<D>()?;
    let r = enclose_step(
        &[point(0)?],
        &[span(0, 1)?],
        &D::ZERO,
        &h,
        16,
        0,
        |_, _, _| constant(slope.clone()),
    )?;
    assert_eq!(r.endpoint, [point(1)?]);
    Ok(())
}

#[test]
fn zero_duration_validates_and_clips_without_callbacks() -> Test {
    let b = span(D::new(11, 1), D::new(12, 1))?;
    let initial = [span(D::new(111, 2), D::new(112, 2))?];
    let r = enclose_step(
        &initial,
        core::array::from_ref(&b),
        &D::ZERO,
        &-D::ZERO,
        1,
        32,
        |_, _, _| Err(RealError::Unresolved),
    )?;
    assert_eq!(
        (r.stop, r.evaluations, r.refinements),
        (Stop::ZeroStep, 0, 0)
    );
    assert_eq!(r.contraction, D::ZERO);
    assert_eq!(&r.path, core::array::from_ref(&b));
    assert_eq!(r.path, r.endpoint);
    assert_eq!(
        enclose_step(&initial, &[point(1)?], &D::ONE, &D::ONE, 1, 0, |_, _, _| {
            Err(RealError::Unresolved)
        }),
        Err(RealError::Domain)
    );
    Ok(())
}

#[test]
fn detect_inconsistent_derivatives_and_propagate_failures() -> Test {
    for change in 0..4 {
        let mut calls = 0;
        let result = enclose_step(
            &[point(0)?],
            &[span(-1, 1)?],
            &D::ZERO,
            &D::ONE,
            16,
            4,
            |_, _, _| {
                calls += 1;
                let mut f = constant(D::ZERO)?;
                if calls == 3 {
                    match change {
                        0 => f.time[0] = point(1)?,
                        1 => f.jacobian[0][0] = point(-1)?,
                        2 => f.value[0] = point(1)?,
                        _ => return Err(RealError::Limit),
                    }
                }
                Ok(f)
            },
        );
        assert_eq!(calls, 3);
        assert_eq!(
            result,
            Err(if change == 3 {
                RealError::Limit
            } else {
                RealError::Domain
            })
        );
    }
    // Constant slope 1 and asserted acceleration 1 give disjoint
    // first- and second-order endpoint enclosures.
    let inconsistent = enclose_step(
        &[point(0)?],
        &[span(0, 1)?],
        &D::ZERO,
        &D::ONE,
        16,
        0,
        |_, _, _| {
            let mut f = constant(D::ONE)?;
            f.time[0] = point(1)?;
            Ok(f)
        },
    );
    assert_eq!(inconsistent, Err(RealError::Domain));
    Ok(())
}

#[test]
fn all_eight_rows_and_uncertain_fixed_parameters() -> Test {
    // Independent y'ᵢ=vᵢ with vᵢ fixed in [−2,1]. The whole path
    // over a negative half-step spans the full initial candidate tube.
    let zero = point(0)?;
    let speed = span(-2, 1)?;
    let expected = span(D::new(-5, 1), 1)?;
    let input: [Bounds; 8] = core::array::from_fn(|_| zero.clone());
    let tube = core::array::from_fn(|_| expected.clone());
    let r = enclose_step(
        &input,
        &tube,
        &D::ZERO,
        &D::new(-5, 1),
        512,
        32,
        |_, _, _| {
            Ok(Field {
                value: core::array::from_fn(|_| speed.clone()),
                time: input.clone(),
                jacobian: core::array::from_fn(|_| input.clone()),
            })
        },
    )?;
    assert_eq!((r.stop, r.refinements), (Stop::Stable, 1));
    assert_eq!(r.endpoint, tube);
    assert_eq!(r.path, tube);
    Ok(())
}

#[test]
fn more_than_32_refinements_count_both_initial_calls() -> Test {
    // For y′ = y/2, y(0) = 0, each Taylor enclosure shrinks by 1/8.
    let half = point(D::new(5, 1))?;
    let r = enclose_step(
        &[point(0)?],
        &[span(0, 1)?],
        &D::ZERO,
        &D::ONE,
        80,
        33,
        |_, [x], mut cx| {
            Ok(Field {
                value: [x.mul_with(&half, &mut cx)?],
                time: [point(0)?],
                jacobian: [[half.clone()]],
            })
        },
    )?;
    assert_eq!(
        (r.stop, r.refinements, r.evaluations),
        (Stop::Budget, 33, 35)
    );
    let exact = point(1)?.div_with(&point(1u128 << 102)?, &mut Context::new(80)?)?;
    assert_eq!(r.endpoint, [point(0)?.hull(exact)]);
    Ok(())
}

#[test]
fn work_limits_precede_evaluation() -> Test {
    let zero = [point(0)?];
    let run = |p, budget, start: &D| {
        enclose_step(&zero, &zero, start, &D::ZERO, p, budget, |_, _, _| {
            Err(RealError::Unresolved)
        })
    };
    for (p, budget) in [(0, 0), (Context::MAX_PRECISION, 0), (1, usize::MAX - 1)] {
        assert_eq!(run(p, budget, &D::ZERO), Err(RealError::Limit));
    }
    for start in [-D::INFINITY, D::INFINITY, D::NAN] {
        assert_eq!(run(1, 0, &start), Err(RealError::Domain));
    }
    let huge = "2".repeat(4097).parse::<D>()?;
    assert_eq!(run(1, 0, &huge), Err(RealError::Unresolved));
    assert_eq!(
        enclose_step(&[], &[], &D::ZERO, &D::ZERO, 1, 0, |_, _, _| Err(
            RealError::Unresolved
        )),
        Err(RealError::Limit)
    );
    let r = enclose_step(
        &zero,
        &[span(0, huge.clone())?],
        &D::ZERO,
        &D::ONE,
        4097,
        0,
        |_, _, _| constant(huge.clone()),
    )?;
    assert_eq!(r.endpoint, [point(huge)?]);
    Ok(())
}

#[test]
fn nine_and_twelve_coordinate_coupled_steps() -> Test {
    // 9 coordinates: coupled chain y'ᵢ = yᵢ₊₁ for i < 8, y'₈ = 0, with
    // initial y₈ = 1 and yᵢ = 0 otherwise. Over [0, 0.5], contraction is 0.5.
    let zero = point(0)?;
    let one = point(1)?;
    let initial9: [Bounds; 9] =
        core::array::from_fn(|i| if i == 8 { one.clone() } else { zero.clone() });
    let tube9: [Bounds; 9] = core::array::from_fn(|i| {
        if i == 8 {
            one.clone()
        } else {
            span(0, 1).expect("valid span")
        }
    });
    let r9 = enclose_step(
        &initial9,
        &tube9,
        &D::ZERO,
        &D::new(5, 1),
        20,
        4,
        |_, y, _| {
            let value = core::array::from_fn(|i| {
                if i < 8 {
                    y[i + 1].clone()
                } else {
                    zero.clone()
                }
            });
            let time = core::array::from_fn(|_| zero.clone());
            let jacobian = core::array::from_fn(|i| {
                core::array::from_fn(|j| {
                    if i < 8 && j == i + 1 {
                        one.clone()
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
    assert_eq!(r9.contraction, D::new(5, 1));
    assert_eq!(r9.endpoint[8], one);
    assert!(r9.endpoint[7].contains(D::new(5, 1)));
    assert!(r9.path[7].encloses(span(0, D::new(5, 1))?));

    // 12 coordinates: independent constant velocities vᵢ = i + 1, exact endpoint.
    let initial12: [Bounds; 12] = core::array::from_fn(|_| zero.clone());
    let tube12 = core::array::from_fn(|i| span(0, (i + 1) as i32).expect("valid span"));
    let r12 = enclose_step(&initial12, &tube12, &D::ZERO, &D::ONE, 16, 2, |_, _, _| {
        Ok(Field {
            value: core::array::from_fn(|i| point((i + 1) as i32).expect("valid point")),
            time: core::array::from_fn(|_| zero.clone()),
            jacobian: core::array::from_fn(|_| core::array::from_fn(|_| zero.clone())),
        })
    })?;
    assert_eq!(r12.stop, Stop::Stable);
    for (i, end) in r12.endpoint.iter().enumerate() {
        assert_eq!(*end, point((i + 1) as i32)?);
    }
    Ok(())
}
