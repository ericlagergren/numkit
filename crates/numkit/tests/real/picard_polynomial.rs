//! Residual certificates for exact and approximate polynomial trajectories.
use numkit::{
    Context, Decimal as D, Status,
    real::{
        Bounds, RealError,
        picard::{Field, PolynomialOptions, validate_polynomial},
    },
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::singleton(x.into())?)
}
fn span(a: impl Into<D>, b: impl Into<D>) -> Result<Bounds, RealError> {
    Ok(Bounds::new(a.into(), b.into())?)
}
fn options(depth: u32) -> PolynomialOptions {
    PolynomialOptions {
        precision: 20,
        depth,
    }
}
fn fixed(speed: i32) -> Result<Field<1>, RealError> {
    Ok(Field {
        value: [point(speed)?],
        time: [point(0)?],
        jacobian: [[point(0)?]],
    })
}

#[test]
fn time_scaling_and_midpoint_cancellation_in_both_directions() -> Test {
    // y′=t, y=t²/2. The residual is identically zero. Subtracting
    // independent ranges for P′ and h f alone gives [−4,4].
    for (start, end, coeffs) in [(0, 2, [2, 0, 0]), (2, 0, [2, -4, 2])] {
        let mut calls = 0;
        let mut inputs = Vec::new();
        let r = validate_polynomial(
            &[point(start)?],
            &[span(-2, 3)?],
            &D::from(start),
            &D::from(end),
            &[&coeffs.map(D::from)],
            options(0),
            |t, [x], mut cx| {
                assert_eq!((cx.precision(), cx.status()), (44, Status::EMPTY));
                cx.raise(Status::INEXACT);
                calls += 1;
                inputs.push((t.clone(), x.clone()));
                Ok(Field {
                    value: [t.clone()],
                    time: [point(1)?],
                    jacobian: [[point(0)?]],
                })
            },
        )?;
        assert_eq!((r.panels, r.evaluations, calls), (1, 3, 3));
        assert_eq!(inputs.last(), Some(&(point(1)?, point(D::new(5, 1))?)));
        assert_eq!(
            (r.initial_error, r.residual, r.lipschitz, r.radius),
            (D::ZERO, D::ZERO, D::ZERO, D::ZERO)
        );
        assert_eq!(r.endpoint, [point(end)?]);
        assert!(r.path[0].encloses(span(0, 2)?));
    }
    Ok(())
}

#[test]
fn coupled_polynomial_satisfies_the_ode_with_lipschitz_one() -> Test {
    // x′=v, v′=2 with x(0)=0 and v(0)=−1. P=(s²−s, 2s−1).
    let r = validate_polynomial(
        &[point(0)?, point(-1)?],
        &[span(-1, 1)?, span(-1, 1)?],
        &D::ZERO,
        &D::ONE,
        &[&[D::ONE, -D::ONE, D::ZERO], &[D::from(2), -D::ONE]],
        options(0),
        |_, [_, v], _| {
            Ok(Field {
                value: [v.clone(), point(2)?],
                time: [point(0)?, point(0)?],
                jacobian: [[point(0)?, point(1)?], [point(0)?, point(0)?]],
            })
        },
    )?;
    assert_eq!((r.lipschitz, r.radius), (D::ONE, D::ZERO));
    assert_eq!(r.endpoint, [point(0)?, point(1)?]);
    assert!(r.path[0].encloses(span(D::new(-25, 2), 0)?));
    assert_eq!(r.path[1], span(-1, 1)?);
    Ok(())
}

#[test]
fn refining_exponential_residual_retains_the_uncertain_family() -> Test {
    // P = 1+s+s²/2, f=y. True residual −s²/2 and E=0.1.
    let mut prior = D::ONE;
    for depth in [0, 1, 3, 6, 7] {
        let initial = span(D::new(95, 2), D::new(11, 1))?;
        let r = validate_polynomial(
            core::array::from_ref(&initial),
            &[span(-1, 5)?],
            &D::ZERO,
            &D::ONE,
            &[&[D::new(5, 1), D::ONE, D::ONE]],
            options(depth),
            |_, [x], _| {
                Ok(Field {
                    value: [x.clone()],
                    time: [point(0)?],
                    jacobian: [[point(1)?]],
                })
            },
        )?;
        assert_eq!(r.panels, 1 << depth);
        assert_eq!(r.evaluations, 2 * r.panels + 1);
        assert_eq!(r.initial_error, D::new(1, 1));
        assert_eq!(r.lipschitz, D::ONE);
        assert!(r.residual >= D::new(5, 1) && r.residual < prior);
        if depth == 0 {
            assert_eq!(r.residual, D::new(625, 3));
        }
        prior = r.residual;
        let mut cx = Context::new(80)?;
        for i in 0..=16 {
            let t = point(D::new(i * 625, 4))?;
            let exact = t.exp_with(&mut cx)?.mul_with(&initial, &mut cx)?;
            let proposal = t
                .square_with(&mut cx)?
                .div_with(&point(2)?, &mut cx)?
                .add_with(&t, &mut cx)?
                .add_with(&point(1)?, &mut cx)?;
            let deviation = exact.sub_with(&proposal, &mut cx)?;
            assert!(span(-&r.radius, r.radius.clone())?.encloses(deviation));
            assert!(r.path[0].encloses(exact.clone()));
            if i == 16 {
                assert!(r.endpoint[0].encloses(exact));
            }
        }
    }
    Ok(())
}

#[test]
fn nonlinear_growth_and_interior_samples() -> Test {
    // y′=y², h=1/8. P=1+s/8 and y(s)=8/(8−s).
    let r = validate_polynomial(
        &[point(1)?],
        &[span(0, 2)?],
        &D::ZERO,
        &D::new(125, 3),
        &[&[D::new(125, 3), D::ONE]],
        options(3),
        |_, [x], mut cx| {
            Ok(Field {
                value: [x.square_with(&mut cx)?],
                time: [point(0)?],
                jacobian: [[x.add_with(x, &mut cx)?]],
            })
        },
    )?;
    assert_eq!(r.lipschitz, D::new(5, 1));
    assert!(r.residual >= D::new(33203125, 9));
    let mut cx = Context::new(80)?;
    for i in 0..=32 {
        let s = point(D::new(i * 3125, 5))?;
        let exact = point(8)?.div_with(&point(8)?.sub_with(&s, &mut cx)?, &mut cx)?;
        let proposal = point(1)?.add_with(&s.div_with(&point(8)?, &mut cx)?, &mut cx)?;
        assert!(span(-&r.radius, r.radius.clone())?.encloses(exact.sub_with(&proposal, &mut cx)?));
        assert!(r.path[0].encloses(exact.clone()));
        if i == 32 {
            assert!(r.endpoint[0].encloses(exact));
        }
    }
    Ok(())
}

#[test]
fn amplification_handles_lipschitz_bounds_above_1024() -> Test {
    // P=0. For y′=L y and y(0)=ε the exact terminal deviation equals
    // the Gronwall radius ε exp(L).
    let run = |l: i32, initial: D| {
        validate_polynomial(
            &[point(initial)?],
            &[span(-1, 1)?],
            &D::ZERO,
            &D::ONE,
            &[&[]],
            options(0),
            |_, [x], mut cx| {
                Ok(Field {
                    value: [point(l)?.mul_with(x, &mut cx)?],
                    time: [point(0)?],
                    jacobian: [[point(l)?]],
                })
            },
        )
    };
    let exact = run(100_000, D::ZERO)?;
    assert_eq!(exact.radius, D::ZERO);
    assert_eq!(exact.path, [point(0)?]);
    let small = "1e-446".parse::<D>()?;
    let r = run(1024, small.clone())?;
    // Independently enclose e by its factorial series, then square ten
    // times. The tail after term 80 is below twice that term.
    let mut cx = Context::new(96)?;
    let mut term = point(1)?;
    let mut sum = term.clone();
    for i in 1..=80 {
        term = term.div_with(&point(i)?, &mut cx)?;
        sum = sum.add_with(&term, &mut cx)?;
    }
    let mut growth = sum
        .clone()
        .hull(sum.add_with(&term.mul_with(&point(2)?, &mut cx)?, &mut cx)?);
    let e = growth.clone();
    for _ in 0..10 {
        growth = growth.square_with(&mut cx)?;
    }
    let reference = point(small.clone())?.mul_with(&growth, &mut cx)?;
    assert!(r.radius >= *reference.as_bounds().1 && r.radius < D::ONE);
    assert!(r.endpoint[0].encloses(reference.clone()));
    let after = run(1025, small)?;
    let amplified = reference.mul_with(&e, &mut cx)?;
    assert!(after.radius >= *amplified.as_bounds().1 && after.radius < D::ONE);
    assert!(after.endpoint[0].encloses(amplified));
    Ok(())
}

#[test]
fn path_check_before_callbacks_and_after_radius_enlargement() -> Test {
    // f=1 and P=1. The error radius exactly 1 needs the entire
    // closed interval [0,2], even though P itself fits [0,1].
    let run = |upper: i32| {
        validate_polynomial(
            &[point(1)?],
            &[span(0, upper)?],
            &D::ZERO,
            &D::ONE,
            &[&[D::ONE]],
            options(0),
            |_, _, _| fixed(1),
        )
    };
    let exact = run(2)?;
    assert_eq!((exact.radius, exact.path), (D::ONE, [span(0, 2)?]));
    assert_eq!(run(1), Err(RealError::Unresolved));
    // The proposed P(s)=2s escapes the tube. No calls outside
    // the original tube are permitted.
    let mut calls = 0;
    let failure = validate_polynomial(
        &[point(0)?],
        &[span(0, 1)?],
        &D::ZERO,
        &D::ONE,
        &[&[D::from(2), D::ZERO]],
        options(1),
        |_, [x], _| {
            assert!(span(0, 1)?.encloses(x.clone()));
            calls += 1;
            fixed(2)
        },
    );
    // The first half fits exactly and is evaluated at its midpoint.
    assert_eq!(calls, 3);
    assert_eq!(failure, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn zero_duration_checks_only_the_initial_discrepancy() -> Test {
    let initial = [span(D::new(111, 2), D::new(112, 2))?];
    let r = validate_polynomial(
        &initial,
        &[span(1, 2)?],
        &D::ZERO,
        &-D::ZERO,
        &[&[D::from(1000), D::ONE]],
        PolynomialOptions {
            precision: 1,
            depth: 6,
        },
        |_, _, _| Err(RealError::Unresolved),
    )?;
    assert_eq!(r.path, initial);
    assert_eq!(r.endpoint, initial);
    assert_eq!((r.evaluations, r.panels), (0, 0));
    assert_eq!((r.initial_error, r.radius), (D::new(12, 2), D::new(12, 2)));
    assert_eq!((r.lipschitz, r.residual), (D::ZERO, D::ZERO));
    Ok(())
}

#[test]
fn field_contradictions_and_failed_midpoints_propagate() -> Test {
    for failure in [true, false] {
        let mut calls = 0;
        let r = validate_polynomial(
            &[point(0)?],
            &[span(-1, 1)?],
            &D::ZERO,
            &D::ONE,
            &[&[]],
            options(1),
            |_, _, _| {
                calls += 1;
                if calls == 5 {
                    if failure {
                        return Err(RealError::Unresolved);
                    }
                    return fixed(1);
                }
                fixed(0)
            },
        );
        assert_eq!(calls, 5);
        assert_eq!(
            r,
            Err(if failure {
                RealError::Unresolved
            } else {
                RealError::Domain
            })
        );
    }
    Ok(())
}

#[test]
fn higher_degree_candidate_uses_every_coefficient() -> Test {
    // P(s) = s^17 for a stationary solution. The maximum residual is 17.
    let mut terms = [const { D::ZERO }; 18];
    terms[0] = D::ONE;
    let r = validate_polynomial(
        &[point(0)?],
        &[span(-17, 18)?],
        &D::ZERO,
        &D::ONE,
        &[&terms],
        options(0),
        |_, _, _| fixed(0),
    )?;
    assert_eq!(r.residual, D::from(17));
    assert_eq!(r.endpoint, [span(-16, 18)?]);
    Ok(())
}

#[test]
fn deepest_grid_has_an_exact_first_midpoint() -> Test {
    // Stop after inspecting the first midpoint. Computing its coefficient
    // as 5^(depth+1) in i128 would overflow on 64-bit targets.
    let options = PolynomialOptions {
        precision: 80,
        depth: usize::BITS - 2,
    };
    let mut calls = 0;
    let r = validate_polynomial(
        &[point(0)?],
        &[point(0)?],
        &D::ZERO,
        &D::ONE,
        &[&[]],
        options,
        |time, _, mut cx| {
            calls += 1;
            if calls == 3 {
                assert_eq!(
                    time.mul_with(&point(1usize << (options.depth + 1))?, &mut cx)?,
                    point(1)?
                );
                return Err(RealError::Unresolved);
            }
            fixed(0)
        },
    );
    assert_eq!(calls, 3);
    assert_eq!(r, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn dimension_and_resource_limits() -> Test {
    let zero = point(0)?;
    let initial: [Bounds; 8] = core::array::from_fn(|_| zero.clone());
    let row: [D; 17] = core::array::from_fn(|_| D::ZERO);
    let model = [row.as_slice(); 8];
    let r = validate_polynomial(
        &initial,
        &initial,
        &D::ZERO,
        &D::ONE,
        &model,
        PolynomialOptions {
            precision: 128,
            depth: 0,
        },
        |_, _, _| {
            Ok(Field {
                value: initial.clone(),
                time: initial.clone(),
                jacobian: core::array::from_fn(|_| initial.clone()),
            })
        },
    )?;
    assert_eq!(r.path, initial);

    let run = |coeffs: &[D], precision, depth| {
        validate_polynomial(
            &[point(0)?],
            &[point(0)?],
            &D::ZERO,
            &D::ZERO,
            &[coeffs],
            PolynomialOptions { precision, depth },
            |_, _, _| Err(RealError::Unresolved),
        )
    };
    for (p, d) in [
        (0, 0),
        (Context::MAX_PRECISION, 0),
        (1, usize::BITS - 1),
        (1, u32::MAX),
    ] {
        assert_eq!(run(&[], p, d), Err(RealError::Limit));
    }
    assert_eq!(run(&[D::NAN], 1, 0), Err(RealError::Domain));
    let huge = "7".repeat(4097).parse::<D>()?;
    assert_eq!(
        run(core::slice::from_ref(&huge), 4097, 0)?.initial_error,
        huge
    );
    assert_eq!(
        validate_polynomial(
            &[],
            &[],
            &D::ZERO,
            &D::ZERO,
            &[],
            options(0),
            |_, _, _| unreachable!(),
        ),
        Err(RealError::Limit)
    );
    Ok(())
}

#[test]
fn nine_and_twelve_coordinate_polynomial_validation() -> Test {
    // 9 coordinates: Pᵢ(s) = (i+1) s for y'ᵢ = i+1 on [0, 1].
    let zero = point(0)?;
    let initial9: [Bounds; 9] = core::array::from_fn(|_| zero.clone());
    let tube9: [Bounds; 9] = core::array::from_fn(|i| span(0, (i + 1) as i32).expect("span"));
    let coeffs9: [[D; 2]; 9] = core::array::from_fn(|i| [D::from((i + 1) as i32), D::ZERO]);
    let coeff_refs9: [&[D]; 9] = core::array::from_fn(|i| coeffs9[i].as_slice());
    let r9 = validate_polynomial(
        &initial9,
        &tube9,
        &D::ZERO,
        &D::ONE,
        &coeff_refs9,
        options(0),
        |_, _, _| {
            Ok(Field {
                value: core::array::from_fn(|i| point((i + 1) as i32).expect("pt")),
                time: core::array::from_fn(|_| zero.clone()),
                jacobian: core::array::from_fn(|_| core::array::from_fn(|_| zero.clone())),
            })
        },
    )?;
    assert_eq!(
        (r9.residual, r9.lipschitz, r9.radius),
        (D::ZERO, D::ZERO, D::ZERO)
    );
    for (i, end) in r9.endpoint.iter().enumerate() {
        assert_eq!(*end, point((i + 1) as i32)?);
    }

    // 12 coordinates: zero stationary solution.
    let initial12: [Bounds; 12] = core::array::from_fn(|_| zero.clone());
    let r12 = validate_polynomial(
        &initial12,
        &initial12,
        &D::ZERO,
        &D::ONE,
        &[&[]; 12],
        options(1),
        |_, _, _| {
            Ok(Field {
                value: initial12.clone(),
                time: initial12.clone(),
                jacobian: core::array::from_fn(|_| initial12.clone()),
            })
        },
    )?;
    assert_eq!(r12.path, initial12);
    assert_eq!(r12.evaluations, 5);

    // 9 coordinates with coupled nonzero superdiagonal Jacobian across all three blocks:
    // for k in 0..3, y'_{3k} = y_{3k+1}, y'_{3k+1} = y_{3k+2}, y'_{3k+2} = 0 with
    // y(0) = (0, 0, 2, 0, 0, 2, 0, 0, 2) and P = (s², 2s, 2, s², 2s, 2, s², 2s, 2).
    // Because P'' is constant, R'(s) vanishes identically and transposition of J fails.
    let one = point(1)?;
    let two = point(2)?;
    let initial_coupled: [Bounds; 9] = core::array::from_fn(|i| {
        if i % 3 == 2 {
            two.clone()
        } else {
            zero.clone()
        }
    });
    let tube_coupled: [Bounds; 9] = core::array::from_fn(|_| span(0, 2).expect("span"));
    let p_quad = [D::ONE, D::ZERO, D::ZERO];
    let p_lin = [D::from(2), D::ZERO];
    let p_const = [D::from(2)];
    let coeffs_coupled: [&[D]; 9] = [
        &p_quad, &p_lin, &p_const, &p_quad, &p_lin, &p_const, &p_quad, &p_lin, &p_const,
    ];
    let r_coupled = validate_polynomial(
        &initial_coupled,
        &tube_coupled,
        &D::ZERO,
        &D::ONE,
        &coeffs_coupled,
        options(1),
        |_, y, _| {
            Ok(Field {
                value: core::array::from_fn(|i| {
                    if i % 3 < 2 {
                        y[i + 1].clone()
                    } else {
                        zero.clone()
                    }
                }),
                time: core::array::from_fn(|_| zero.clone()),
                jacobian: core::array::from_fn(|i| {
                    core::array::from_fn(|j| {
                        if i % 3 < 2 && j == i + 1 {
                            one.clone()
                        } else {
                            zero.clone()
                        }
                    })
                }),
            })
        },
    )?;
    assert_eq!(r_coupled.lipschitz, D::ONE);
    assert_eq!(r_coupled.residual, D::ZERO);
    assert_eq!(r_coupled.radius, D::ZERO);
    for (i, end) in r_coupled.endpoint.iter().enumerate() {
        assert_eq!(*end, if i % 3 == 0 { one.clone() } else { two.clone() });
    }
    Ok(())
}
