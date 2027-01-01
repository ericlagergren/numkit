//! Check augmented Lagrangians against analytic solutions and KKT conditions.
#![cfg(feature = "solve")]
use numkit::{
    Context, ConversionError as Error, Decimal as D, Rounding, Status,
    lbfgs::{AugmentedOptions, AugmentedSample, AugmentedStop, Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn scalar(cx: &mut Context, x: &D) -> AugmentedSample<1> {
    let g = cx.sub(x, &D::from(2));
    let square = cx.mul(&g, &g);
    AugmentedSample {
        value: cx.mul(&square, &D::new(5, 1)),
        gradient: [g],
        equalities: vec![(cx.sub(x, &D::ONE), [D::ONE])],
        inequalities: vec![],
    }
}

#[test]
fn cancelling_constraint_gradients_preserve_stationarity_residual() -> Test {
    // f = x and h = ±10^48 x + y + 10^−14. At the origin both updated
    // multipliers are 10^−13. Their x terms cancel, leaving ∂L/∂x = 1.
    let options = AugmentedOptions {
        inner: Options {
            max_iterations: 0,
            ..Default::default()
        },
        ..Default::default()
    };
    let report = options.minimize(
        [D::ZERO, D::ZERO],
        &[-D::ONE, -D::ONE],
        &[D::ONE, D::ONE],
        |cx, [x, y]| {
            let a = D::new(1, -48);
            let b = cx.add(y, &D::new(1, 14));
            Ok(AugmentedSample {
                value: x.clone(),
                gradient: [D::ONE, D::ZERO],
                equalities: vec![
                    (cx.fma(&a, x, &b), [a.clone(), D::ONE]),
                    (cx.fma(&-&a, x, &b), [-a, D::ONE]),
                ],
                inequalities: vec![],
            })
        },
    )?;
    assert_eq!(report.stop, AugmentedStop::Inner(Stop::Limit));
    assert_eq!(report.equality_multipliers, [D::new(1, 13), D::new(1, 13)]);
    assert_eq!(report.projected_gradient, [D::ONE, D::new(2, 13)]);
    assert_eq!(report.stationarity, D::ONE);
    Ok(())
}

#[test]
fn exact_dual_sequence_and_callback_isolation() -> Test {
    // min (x−2)²/2 with x = 1, ρ = 1. Minimizing the augmented
    // quadratic gives x_k = 1 + 2^−k and λ_k = 1 − 2^−k for k ≥ 1.
    let mut gap = D::ONE;
    for k in 0..=8 {
        let o = AugmentedOptions {
            initial_penalty: D::ONE,
            max_penalty: D::ONE,
            max_outer_iterations: k,
            tolerance: D::ZERO,
            ..Default::default()
        };
        let mut calls = 0;
        let r = o.minimize([-D::ONE], &[D::ZERO], &[D::from(10)], |cx, [x]| {
            calls += 1;
            assert_eq!(cx.rounding, Rounding::HalfEven);
            assert_eq!(cx.status(), Status::EMPTY);
            let s = scalar(cx, x);
            cx.rounding = Rounding::Floor;
            cx.raise(Status::INVALID_OPERATION);
            Ok(s)
        })?;
        assert_eq!(r.stop, AugmentedStop::OuterLimit);
        assert_eq!(r.iterations, k);
        assert_eq!(r.inner_iterations, u64::from(k));
        assert_eq!(r.evaluations, calls);
        assert_eq!(calls, 1 + 4 * u64::from(k));
        assert_eq!(r.penalty, D::ONE);
        assert_eq!(r.equality_multipliers, [D::ONE - &gap]);
        assert_eq!(r.feasibility, gap);
        assert_eq!(r.complementarity, D::ZERO);
        if k == 0 {
            assert_eq!(r.point, [D::ZERO]);
            assert_eq!(r.inner_stop, None);
            assert_eq!(r.stationarity, D::from(2));
        } else {
            assert_eq!(r.point, [D::ONE + &gap]);
            assert_eq!(r.equalities, [gap.clone()]);
            assert_eq!(r.inner_stop, Some(Stop::Zero));
            assert_eq!(r.projected_gradient, [D::ZERO]);
        }
        gap *= D::new(5, 1);
    }
    Ok(())
}

fn disk(cx: &mut Context, [x, y]: &[D; 2]) -> AugmentedSample<2> {
    let u = cx.sub(x, &D::from(4));
    let v = cx.sub(y, &D::from(3));
    let square = cx.mul_add_mul(&u, &u, &v, &v);
    let radius = cx.mul_add_mul(x, x, y, y);
    AugmentedSample {
        value: cx.mul(&square, &D::new(5, 1)),
        gradient: [u, v],
        equalities: vec![(cx.sub(x, y), [D::ONE, -D::ONE])],
        inequalities: vec![
            (cx.sub(&radius, &D::from(2)), [cx.add(x, x), cx.add(y, y)]),
            (-x, [-D::ONE, D::ZERO]),
        ],
    }
}

#[test]
fn mixed_constraints_and_complementarity() -> Test {
    // Project (4,3) to x=y in the disk x²+y² ≤ 2 with x ≥ 0.
    // At (1,1), (-3,-2) + λ(1,-1) + μ(2,2) = 0.
    let o = AugmentedOptions::default();
    let r = o.minimize(
        [2, 1].map(D::from),
        &[-10, -10].map(D::from),
        &[10, 10].map(D::from),
        |cx, x| Ok(disk(cx, x)),
    )?;
    assert_eq!(r.stop, AugmentedStop::Tolerance, "{r:?}");
    assert!(r.point.iter().all(|x| (x - &D::ONE).abs() < D::new(1, 9)));
    let [lambda] = r.equality_multipliers.as_slice() else {
        return Err("missing multiplier".into());
    };
    let [mu, inactive] = r.inequality_multipliers.as_slice() else {
        return Err("missing multipliers".into());
    };
    assert!((lambda - &D::new(5, 1)).abs() < D::new(1, 9));
    assert!((mu - &D::new(125, 2)).abs() < D::new(1, 9));
    assert_eq!(inactive, &D::ZERO);

    let mut cx = Context::new(o.inner.precision)?;
    let sample = disk(&mut cx, &r.point);
    let [(h, _)] = sample.equalities.as_slice() else {
        return Err("missing equality".into());
    };
    let [(c, _), (slack, _)] = sample.inequalities.as_slice() else {
        return Err("missing inequalities".into());
    };
    assert_eq!(r.value, sample.value);
    assert_eq!(r.gradient, sample.gradient);
    assert_eq!(r.equalities, core::slice::from_ref(h));
    assert_eq!(r.inequalities, [c.clone(), slack.clone()]);
    assert_eq!(r.complementarity, cx.mul(mu, c).abs());
    assert_eq!(
        r.feasibility,
        if c > &h.abs() { c.clone() } else { h.abs() }
    );
    for residual in [r.stationarity, r.feasibility, r.complementarity] {
        assert!(residual <= o.tolerance);
    }
    Ok(())
}

#[test]
fn nonlinear_equality_and_active_box() -> Test {
    // On [0.1, 3] the only root of x²−1 is 1, with λ=1/2.
    let o = AugmentedOptions::default();
    let r = o.minimize([D::from(2)], &[D::new(1, 1)], &[D::from(3)], |cx, [x]| {
        let mut s = scalar(cx, x);
        s.equalities = vec![(cx.fma(x, x, &-D::ONE), [cx.add(x, x)])];
        Ok(s)
    })?;
    assert_eq!(r.stop, AugmentedStop::Tolerance, "{r:?}");
    assert!((&r.point[0] - &D::ONE).abs() < D::new(1, 9));
    assert!((&r.equality_multipliers[0] - &D::new(5, 1)).abs() < D::new(1, 9));

    // Project (−1,2) onto the nonnegative part of x+y=1.
    let r = o.minimize(
        [D::ONE, D::ZERO],
        &[D::ZERO, D::ZERO],
        &[3, 3].map(D::from),
        |cx, [x, y]| {
            let u = cx.add(x, &D::ONE);
            let v = cx.sub(y, &D::from(2));
            let square = cx.mul_add_mul(&u, &u, &v, &v);
            let sum = cx.add(x, y);
            Ok(AugmentedSample {
                value: cx.mul(&square, &D::new(5, 1)),
                gradient: [u, v],
                equalities: vec![(cx.sub(&sum, &D::ONE), [D::ONE, D::ONE])],
                inequalities: vec![],
            })
        },
    )?;
    assert_eq!(r.stop, AugmentedStop::Tolerance, "{r:?}");
    let [x, y] = &r.point;
    assert_eq!(x, &D::ZERO);
    assert!((y - &D::ONE).abs() < D::new(1, 9));
    assert!((&r.equality_multipliers[0] - &D::ONE).abs() < D::new(1, 9));
    assert_eq!(r.gradient[0], D::ONE);
    assert_eq!(r.projected_gradient[0], D::ZERO);
    Ok(())
}

#[test]
fn budget_and_penalty_stops() -> Test {
    // Constant positive c. Each update adds ρ to the multiplier.
    let o = AugmentedOptions {
        initial_penalty: D::ONE,
        max_penalty: D::from(7),
        ..Default::default()
    };
    let r = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |_, _| {
        Ok(AugmentedSample {
            value: D::ZERO,
            gradient: [D::ZERO],
            equalities: vec![],
            inequalities: vec![(D::ONE, [D::ZERO])],
        })
    })?;
    assert_eq!(r.stop, AugmentedStop::PenaltyLimit);
    assert_eq!(r.iterations, 2);
    assert_eq!(r.inner_iterations, 0);
    assert_eq!(r.evaluations, 5);
    assert_eq!(r.penalty, D::from(7));
    assert_eq!(r.inequality_multipliers, [D::from(8)]);
    assert_eq!(r.complementarity, D::from(8));
    assert_eq!(r.feasibility, D::ONE);

    let o = AugmentedOptions {
        inner: Options {
            max_iterations: 0,
            ..Default::default()
        },
        ..o
    };
    let r = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
        Ok(scalar(cx, x))
    })?;
    assert_eq!(r.stop, AugmentedStop::Inner(Stop::Limit));
    assert_eq!(r.inner_stop, Some(Stop::Limit));
    assert_eq!(r.iterations, 1);
    assert_eq!(r.evaluations, 3);
    assert_eq!(r.point, [D::ZERO]);
    assert_eq!(r.equality_multipliers, [-D::ONE]);
    assert_eq!(r.gradient, [D::from(-2)]);
    assert_eq!(r.projected_gradient, [-D::ONE]);
    Ok(())
}

#[test]
fn rejected_trial_cannot_replace_reported_sample() -> Test {
    let o = AugmentedOptions {
        inner: Options {
            max_line_search: 1,
            ..Default::default()
        },
        ..Default::default()
    };
    for nonfinite in [false, true] {
        let mut calls = vec![];
        let r = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
            calls.push(x.clone());
            // f(1) < f(0) but misses the Armijo threshold.
            let y = cx.mul(&D::new(99999, 5), x);
            let c = if nonfinite && x == &D::ONE {
                D::NAN
            } else {
                -x
            };
            Ok(AugmentedSample {
                value: cx.fma(&y, x, &-x),
                gradient: [cx.fma(&D::from(2), &y, &-D::ONE)],
                equalities: vec![],
                inequalities: vec![(c, [-D::ONE])],
            })
        })?;
        assert_eq!(calls, [D::ZERO, D::ZERO, D::ONE, D::ZERO]);
        assert_eq!(r.evaluations, 4);
        assert_eq!(r.stop, AugmentedStop::Inner(Stop::LineSearch));
        assert_eq!(r.point, [D::ZERO]);
        assert_eq!(r.value, D::ZERO);
        assert_eq!(r.gradient, [-D::ONE]);
        assert_eq!(r.inequalities, [D::ZERO]);
        assert_eq!(r.inequality_multipliers, [D::ZERO]);
        assert_eq!(r.stationarity, D::ONE);
    }
    Ok(())
}

#[test]
fn invalid_settings_and_row_contracts() {
    let o = AugmentedOptions::default();
    for (options, error) in [
        (
            AugmentedOptions {
                tolerance: -D::ONE,
                ..o.clone()
            },
            Error::Invalid,
        ),
        (
            AugmentedOptions {
                initial_penalty: D::ZERO,
                ..o.clone()
            },
            Error::Invalid,
        ),
        (
            AugmentedOptions {
                max_penalty: D::ONE,
                ..o.clone()
            },
            Error::Invalid,
        ),
        (
            AugmentedOptions {
                tolerance: D::NAN,
                ..o.clone()
            },
            Error::NonFinite,
        ),
    ] {
        assert_eq!(
            options.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |_, _| Err(
                Error::DivisionByZero
            )),
            Err(error)
        );
    }
    let changed = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
        let mut s = scalar(cx, x);
        if x > &D::ZERO {
            s.inequalities = s.equalities;
            s.equalities = vec![];
        }
        Ok(s)
    });
    assert_eq!(changed, Err(Error::Invalid));
    let bad = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
        let mut s = scalar(cx, x);
        s.inequalities.push((D::ZERO, [D::INFINITY]));
        Ok(s)
    });
    assert_eq!(bad, Err(Error::NonFinite));
    let trial = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
        if x > &D::ZERO {
            return Err(Error::DivisionByZero);
        }
        Ok(scalar(cx, x))
    });
    assert_eq!(trial, Err(Error::DivisionByZero));
}

#[test]
fn accepts_constraints_and_budgets_past_former_limits() -> Test {
    // 1 equality + 35 strictly inactive inequalities = 36 constraints (> 32).
    let o = AugmentedOptions {
        inner: Options {
            max_iterations: 5000,
            ..Options::default()
        },
        max_outer_iterations: 300,
        max_penalty: D::new(1, -80),
        ..AugmentedOptions::default()
    };
    let r = o.minimize([D::ZERO], &[D::ZERO], &[D::from(3)], |cx, [x]| {
        let mut s = scalar(cx, x);
        s.inequalities = vec![(cx.sub(x, &D::from(10)), [D::ONE]); 35];
        Ok(s)
    })?;
    assert_eq!(r.stop, AugmentedStop::Tolerance, "{r:?}");
    assert_eq!(r.inequalities.len(), 35);
    assert!((&r.point[0] - D::ONE).abs() < D::new(1, 9));
    assert!((&r.equality_multipliers[0] - D::ONE).abs() < D::new(1, 9));
    assert!(r.inequality_multipliers.iter().all(D::is_zero));

    // Penalty cap past 10^64 reaches PenaltyLimit at 10^80.
    let big_penalty = AugmentedOptions {
        initial_penalty: D::new(1, -70),
        max_penalty: D::new(1, -80),
        max_outer_iterations: 300,
        ..AugmentedOptions::default()
    };
    let r = big_penalty.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |_, _| {
        Ok(AugmentedSample {
            value: D::ZERO,
            gradient: [D::ZERO],
            equalities: vec![],
            inequalities: vec![(D::ONE, [D::ZERO])],
        })
    })?;
    assert_eq!(r.stop, AugmentedStop::PenaltyLimit);
    assert_eq!(r.penalty, D::new(1, -80));
    Ok(())
}
