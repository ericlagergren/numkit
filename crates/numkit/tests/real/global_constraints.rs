//! Feasibility, conditional lower bounds and certified objective gaps.
use numkit::{
    Context, Decimal as D,
    real::{
        Bounds, RealError,
        global::{
            ConstrainedOutcome::{Feasible, Infeasible, Unresolved},
            ConstrainedStop as Stop, Values, minimize_constrained,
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

fn values(objective: Bounds, g: Bounds) -> Values<1> {
    Values {
        objective,
        constraints: [g],
    }
}

#[test]
fn nonlinear_constraints_ignore_the_unconstrained_minimum() -> Test {
    // The lower half of the box outside the open unit disk. f=x²+y².
    // (0,0) looks attractive but violates the first inequality.
    let image = |x: &Bounds, y: &Bounds, mut cx: Context| -> Result<_, RealError> {
        let f = x
            .square_with(&mut cx)?
            .add_with(&y.square_with(&mut cx)?, &mut cx)?;
        let g = point(1)?.sub_with(&f, &mut cx)?;
        Ok(Values {
            objective: f,
            constraints: [g, y.clone()],
        })
    };
    let mut enclosing = span(0, 2)?;
    for budget in [0, 1, 4, 16, 128] {
        let (mut boxes, mut points) = (0, 0);
        let r = minimize_constrained(
            &[span(-1, 1)?, span(-1, 1)?],
            24,
            &D::ZERO,
            budget,
            |[x, y], cx| {
                boxes += 1;
                image(x, y, cx)
            },
            |[x, y], cx| {
                points += 1;
                image(&point(x.clone())?, &point(y.clone())?, cx)
            },
        )?;
        assert_eq!((r.box_evaluations, r.point_evaluations), (boxes, points));
        assert_eq!(boxes, 2 * r.splits + 1);
        assert_eq!(points, 2 * r.splits + 3);
        let Feasible {
            point: [x, y],
            values,
            minimum,
            gap,
        } = r.outcome
        else {
            return Err("expected Feasible outcome".into());
        };
        let f = &x * &x + &y * &y;
        assert!(f >= D::ONE && y <= D::ZERO);
        assert_eq!(values.objective, point(f.clone())?);
        assert_eq!(values.constraints, [point(D::ONE - &f)?, point(y)?]);
        assert!(minimum.contains(D::ONE));
        assert!(minimum.as_bounds().0 + &gap >= f);
        assert!(enclosing.encloses(minimum.clone()));
        enclosing = minimum;
        if budget == 128 {
            assert!(r.infeasible_boxes > 0 && r.pruned > 0);
            assert!(*enclosing.as_bounds().0 > D::ZERO);
        }
    }
    Ok(())
}

#[test]
fn infeasible_cover_needs_both_constraints() -> Test {
    // No point satisfies x≥0.75 and x≤0.25. Neither inequality alone
    // excludes the input, and a large target cannot prove feasibility.
    let image = |x: &Bounds, mut cx: Context| -> Result<_, RealError> {
        Ok(Values {
            objective: x.clone(),
            constraints: [
                point(D::new(75, 2))?.sub_with(x, &mut cx)?,
                x.sub_with(&point(D::new(25, 2))?, &mut cx)?,
            ],
        })
    };
    for budget in [0, 1, 2] {
        let r = minimize_constrained(
            &[span(0, 1)?],
            8,
            &D::from(100),
            budget,
            |[x], cx| image(x, cx),
            |[x], cx| image(&point(x.clone())?, cx),
        )?;
        assert_eq!(r.pruned, 0);
        if budget == 0 {
            assert_eq!(
                r.outcome,
                Unresolved {
                    lower_bound: D::ZERO
                }
            );
            assert_eq!((r.stop, r.infeasible_boxes), (Stop::Budget, 0));
        } else {
            assert_eq!(r.outcome, Infeasible);
            assert_eq!(
                (r.stop, r.infeasible_boxes, r.splits),
                (Stop::Infeasible, 2, 1)
            );
        }
    }
    Ok(())
}

#[test]
fn two_sided_equality_contact_remains_feasible() -> Test {
    // The only feasible point is x=0.5. Both closed children include it.
    let half = D::new(5, 1);
    let image = |x: &Bounds, mut cx: Context| -> Result<_, RealError> {
        let h = point(half.clone())?;
        Ok(Values {
            objective: x.clone(),
            constraints: [x.sub_with(&h, &mut cx)?, h.sub_with(x, &mut cx)?],
        })
    };
    let r = minimize_constrained(
        &[span(0, 1)?],
        8,
        &D::new(125, 3),
        3,
        |[x], cx| image(x, cx),
        |[x], cx| image(&point(x.clone())?, cx),
    )?;
    let Feasible {
        point: chosen,
        values,
        minimum,
        gap,
    } = r.outcome
    else {
        return Err("expected Feasible outcome".into());
    };
    assert_eq!(
        (r.stop, r.splits, r.infeasible_boxes, r.pruned),
        (Stop::Target, 3, 2, 0)
    );
    assert_eq!(&chosen, core::array::from_ref(&half));
    assert_eq!(values.constraints, [point(0)?, point(0)?]);
    assert_eq!(minimum, span(D::new(375, 3), half)?);
    assert_eq!(gap, D::new(125, 3));
    Ok(())
}

#[test]
fn thin_nondecimal_equality_cannot_certify_a_point() -> Test {
    // The true feasible set {1/3} is nonempty. No Decimal probe lies in it.
    let image = |x: &Bounds, mut cx: Context| -> Result<_, RealError> {
        let three_x = x.mul_with(&point(3)?, &mut cx)?;
        Ok(Values {
            objective: x.clone(),
            constraints: [
                three_x.sub_with(&point(1)?, &mut cx)?,
                point(1)?.sub_with(&three_x, &mut cx)?,
            ],
        })
    };
    let mut prior = D::ZERO;
    let exact = Context::new(16)?;
    for budget in [0, 1, 4, 32] {
        let r = minimize_constrained(
            &[span(0, 1)?],
            2,
            &D::ONE,
            budget,
            |[x], _| image(x, exact),
            |[x], _| image(&point(x.clone())?, exact),
        )?;
        let Unresolved { lower_bound } = r.outcome else {
            return Err("expected Unresolved outcome".into());
        };
        assert!(lower_bound >= prior && &lower_bound * D::from(3) < D::ONE);
        prior = lower_bound;
        if budget == 32 {
            assert_eq!((r.stop, prior.clone()), (Stop::Stalled, D::new(33, 2)));
        } else {
            assert_eq!(r.stop, Stop::Budget);
        }
    }
    Ok(())
}

#[test]
fn a_shared_boundary_refines_an_earlier_probe_without_repeating_it() -> Test {
    let half = D::new(5, 1);
    for budget in [0, 1] {
        let r = minimize_constrained(
            &[span(0, 1)?],
            16,
            &D::ZERO,
            budget,
            |[x], mut cx| {
                let g = x.sub_with(&point(half.clone())?, &mut cx)?;
                Ok(values(g.square_with(&mut cx)?, g))
            },
            |[x], _| {
                let d = x - &half;
                Ok(values(point(&d * &d)?, span(-1, 1)?))
            },
        )?;
        if budget == 0 {
            assert_eq!(
                r.outcome,
                Unresolved {
                    lower_bound: D::ZERO
                }
            );
        } else {
            assert_eq!((r.stop, r.point_evaluations), (Stop::Target, 5));
            let Feasible {
                point: chosen,
                values: v,
                minimum,
                gap,
            } = r.outcome
            else {
                return Err("expected Feasible outcome".into());
            };
            assert_eq!(&chosen, core::array::from_ref(&half));
            assert_eq!(v, values(point(0)?, point(0)?));
            assert_eq!(minimum, point(0)?);
            assert_eq!(gap, D::ZERO);
        }
    }
    Ok(())
}

#[test]
fn singleton_exclusion_uncertainty_and_equality() -> Test {
    for (g, stop) in [
        (point(1)?, Stop::Infeasible),
        (span(-1, 1)?, Stop::Stalled),
        (point(-D::ZERO)?, Stop::Target),
    ] {
        let r = minimize_constrained(
            &[point(2)?],
            8,
            &D::ZERO,
            1,
            |_, _| Ok(values(span(-10, 10)?, span(-1, 1)?)),
            |_, _| Ok(values(point(4)?, g.clone())),
        )?;
        assert_eq!(
            (r.stop, r.box_evaluations, r.point_evaluations),
            (stop, 1, 1)
        );
        match r.outcome {
            Infeasible => assert_eq!((r.infeasible_boxes, stop), (1, Stop::Infeasible)),
            Unresolved { lower_bound } => {
                assert_eq!((lower_bound, stop), (D::from(4), Stop::Stalled))
            }
            Feasible { minimum, .. } => assert_eq!((minimum, stop), (point(4)?, Stop::Target)),
        }
    }
    Ok(())
}

#[test]
fn search_broadly_before_accepting_an_incumbent() -> Test {
    // The leftmost box always has the lowest objective bound. No
    // feasible sample is certified, so both halves should get a turn.
    let mut boxes = Vec::new();
    let r = minimize_constrained(
        &[span(0, 4)?],
        8,
        &D::ZERO,
        3,
        |[x], _| {
            boxes.push(x.clone());
            Ok(values(x.clone(), span(-1, 1)?))
        },
        |[x], _| Ok(values(point(x.clone())?, span(-1, 1)?)),
    )?;
    assert_eq!(r.stop, Stop::Budget);
    assert_eq!(
        r.outcome,
        Unresolved {
            lower_bound: D::ZERO
        }
    );
    assert_eq!(
        boxes,
        [
            span(0, 4)?,
            span(0, 2)?,
            span(2, 4)?,
            span(0, 1)?,
            span(1, 2)?,
            span(2, 3)?,
            span(3, 4)?
        ]
    );
    Ok(())
}

#[test]
fn constraint_errors_propagate_even_on_excluded_leaves() -> Test {
    let run = |images: &[Bounds], probe: Bounds| {
        let mut it = images.iter();
        minimize_constrained(
            &[span(0, 1)?],
            8,
            &D::ZERO,
            2,
            |_, _| {
                Ok(values(
                    point(0)?,
                    it.next().cloned().ok_or(RealError::Unresolved)?,
                ))
            },
            |_, _| Ok(values(point(0)?, probe.clone())),
        )
    };
    assert_eq!(run(&[point(1)?], point(-1)?), Err(RealError::Domain));
    assert_eq!(
        run(&[span(-1, 1)?, point(2)?], span(-1, 1)?),
        Err(RealError::Domain)
    );
    // The right box is excluded. A later left descendant contradicts
    // its constraint range at the shared boundary.
    let root = span(-1, 1)?;
    assert_eq!(
        run(
            &[
                root.clone(),
                root.clone(),
                point(1)?,
                root.clone(),
                point(-1)?
            ],
            root.clone()
        ),
        Err(RealError::Domain)
    );
    assert_eq!(
        run(core::array::from_ref(&root), root.clone()),
        Err(RealError::Unresolved)
    );
    let giant = point("2".repeat(4097).parse::<D>()?)?;
    assert_eq!(
        run(core::array::from_ref(&giant), giant.clone())?.outcome,
        Infeasible
    );
    assert_eq!(
        run(core::array::from_ref(&giant), root),
        Err(RealError::Domain)
    );
    assert_eq!(run(&[point(1)?], giant), Err(RealError::Domain));
    Ok(())
}

#[test]
fn constraint_count_limits_and_nine_plus_independent_constraints() -> Test {
    fn check<const M: usize>() -> Result<(), RealError> {
        minimize_constrained::<1, M>(
            &[point(1)?],
            8,
            &D::ZERO,
            1,
            |_, _| Err(RealError::Domain),
            |_, _| Err(RealError::Domain),
        )
        .map(|_| ())
    }
    assert_eq!(check::<0>(), Err(RealError::Limit));

    let fixed = point(1)?;
    let axes: [Bounds; 9] = core::array::from_fn(|_| fixed.clone());
    let zero = point(0)?;
    let image = Values::<9> {
        objective: fixed.clone(),
        constraints: core::array::from_fn(|_| zero.clone()),
    };
    let r = minimize_constrained(
        &axes,
        512,
        &D::ZERO,
        numkit::real::global::MAX_SPLITS,
        |_, _| Ok(image.clone()),
        |_, _| Ok(image.clone()),
    )?;
    assert_eq!((r.stop, r.point_evaluations), (Stop::Target, 1));
    assert_eq!(
        r.outcome,
        Feasible {
            point: core::array::from_fn(|_| D::ONE),
            values: image,
            minimum: fixed,
            gap: D::ZERO
        }
    );

    // 9 coordinates and 9 independent constraints on [0, 2]^9, minimizing Σ xᵢ:
    // x₀ ≥ 1.5 (violated at initial midpoint 1) and xᵢ ≥ (i + 1) / 10 for i ≥ 1.
    // Only the upper corner (2,...,2) with objective 18 is initially feasible,
    // so target 10 forces subdivision before certifying a tighter feasible point.
    let domain9: [Bounds; 9] = core::array::from_fn(|_| span(0, 2).expect("valid span"));
    let thresholds9: [D; 9] = core::array::from_fn(|i| {
        if i == 0 {
            D::new(15, 1)
        } else {
            D::new(i as i128 + 1, 1)
        }
    });
    let bounds9 = |xs: &[Bounds; 9], mut cx: Context| -> Result<Values<9>, RealError> {
        let mut objective = point(0)?;
        for x in xs {
            objective = objective.add_with(x, &mut cx)?;
        }
        let mut constraints = Vec::with_capacity(9);
        for (x, threshold) in xs.iter().zip(&thresholds9) {
            constraints.push(point(threshold.clone())?.sub_with(x, &mut cx)?);
        }
        let constraints: [Bounds; 9] = constraints.try_into().map_err(|_| RealError::Domain)?;
        Ok(Values {
            objective,
            constraints,
        })
    };
    let r9 = minimize_constrained(
        &domain9,
        16,
        &D::from(10),
        16,
        |xs, cx| bounds9(xs, cx),
        |xs, cx| {
            let mut singletons = Vec::with_capacity(9);
            for x in xs {
                singletons.push(point(x.clone())?);
            }
            let singletons: [Bounds; 9] = singletons.try_into().map_err(|_| RealError::Domain)?;
            bounds9(&singletons, cx)
        },
    )?;
    let Feasible {
        point: pt,
        values,
        minimum,
        gap,
    } = r9.outcome
    else {
        return Err("expected Feasible outcome for 9 constraints".into());
    };
    assert_eq!(r9.stop, Stop::Target);
    assert!(r9.splits > 0 && r9.infeasible_boxes > 0);
    assert!(gap <= D::from(10));
    // All 9 independent constraints must hold and match threshold − pt[i].
    for (i, c) in values.constraints.iter().enumerate() {
        assert!(*c.as_bounds().1 <= D::ZERO);
        assert_eq!(*c, point(&thresholds9[i] - &pt[i])?);
        assert!(pt[i] >= thresholds9[i]);
    }
    // The true constrained minimum is 1.5 + (2+3+4+5+6+7+8+9)/10 = 5.9.
    assert!(minimum.contains(D::new(59, 1)));

    // 10 independent constraints on 10 coordinates where the 10th constraint alone
    // proves infeasibility.
    let domain10: [Bounds; 10] = core::array::from_fn(|_| span(0, 1).expect("valid span"));
    let r_inf = minimize_constrained(
        &domain10,
        16,
        &D::ZERO,
        4,
        |xs, mut cx| {
            let mut constraints: [Bounds; 10] = core::array::from_fn(|i| {
                xs[i]
                    .sub_with(&point(1).expect("one"), &mut cx)
                    .expect("sub")
            });
            constraints[9] = point(2)?.sub_with(&xs[9], &mut cx)?;
            Ok(Values {
                objective: xs[0].clone(),
                constraints,
            })
        },
        |xs, _| {
            let mut constraints: [Bounds; 10] =
                core::array::from_fn(|i| point(&xs[i] - D::ONE).expect("pt"));
            constraints[9] = point(D::from(2) - &xs[9])?;
            Ok(Values {
                objective: point(xs[0].clone())?,
                constraints,
            })
        },
    )?;
    assert_eq!(r_inf.stop, Stop::Infeasible);
    assert_eq!(r_inf.outcome, Infeasible);
    Ok(())
}
