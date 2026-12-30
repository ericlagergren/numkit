//! Primal barrier paths, interior checks and KKT residuals.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError as Error, Decimal as D, MAX_EXPONENT, Rounding, Status,
    lbfgs::{BarrierOptions, BarrierSample, BarrierStop, Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn linear(cx: &mut Context, x: &D) -> BarrierSample<1> {
    BarrierSample {
        value: -x,
        gradient: [-D::ONE],
        inequalities: vec![(cx.sub(x, &D::ONE), [D::ONE])],
    }
}

#[test]
fn central_path_and_callback_contract() -> Test {
    // min −x with x ≤ 1 has exact central path x(τ)=1−τ, μ=1.
    for steps in [0, 1, 2, 5, 8, 32] {
        let o = BarrierOptions {
            max_outer_iterations: steps,
            ..Default::default()
        };
        let mut calls = 0;
        let r = o.minimize([-D::ONE], &[D::ZERO], &[D::from(2)], |cx, [x]| {
            assert!(x >= &D::ZERO && x <= &D::from(2));
            assert_eq!(cx.status(), Status::EMPTY);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            let s = linear(cx, x);
            calls += 1;
            cx.rounding = Rounding::Down;
            cx.raise(Status::UNDERFLOW);
            Ok(s)
        })?;
        assert_eq!(calls, r.evaluations);
        assert_eq!(r.feasibility, D::ZERO);
        assert_eq!(r.gradient, [-D::ONE]);
        assert_eq!(r.value, -&r.point[0]);
        assert!(r.point[0] < D::ONE);
        assert!(r.inequalities[0] < D::ZERO);
        assert_eq!(r.weight, D::new(1, r.iterations.saturating_sub(1) as i32));
        assert!((&r.point[0] + &r.weight - D::ONE).abs() < D::new(1, 12));
        assert!((&r.multipliers[0] - &D::ONE).abs() < D::new(1, 10));
        if steps == 32 {
            assert_eq!(r.stop, BarrierStop::Tolerance, "{r:?}");
            assert!(r.stationarity <= o.tolerance);
            assert!(r.complementarity <= o.tolerance);
        } else {
            assert_eq!(r.stop, BarrierStop::OuterLimit, "{r:?}");
            assert_eq!(r.iterations, steps);
        }
        if steps == 0 {
            assert_eq!(r.inner_stop, None);
            assert_eq!(r.evaluations, 1);
            assert_eq!(r.point, [D::ZERO]);
        }
    }
    Ok(())
}

fn disk(cx: &mut Context, [x, y]: &[D; 2]) -> BarrierSample<2> {
    let g = [D::from(-3), D::from(-4)];
    let value = cx.mul_add_mul(&g[0], x, &g[1], y);
    let radius = cx.mul_add_mul(x, x, y, y);
    BarrierSample {
        value,
        gradient: g,
        inequalities: vec![(cx.sub(&radius, &D::ONE), [cx.add(x, x), cx.add(y, y)])],
    }
}

#[test]
fn disk_minimizer_and_residuals() -> Test {
    // min −3x−4y over the unit disk. At the limit (3/5,4/5), μ=5/2.
    let o = BarrierOptions::default();
    let mut rejected = 0;
    let r = o.minimize(
        [D::ZERO, D::ZERO],
        &[-2, -2].map(D::from),
        &[2, 2].map(D::from),
        |cx, x| {
            let s = disk(cx, x);
            if s.inequalities[0].0 >= D::ZERO {
                rejected += 1;
            }
            Ok(s)
        },
    )?;
    assert!(rejected > 0);
    assert_eq!(r.stop, BarrierStop::Tolerance, "{r:?}");
    let [x, y] = &r.point;
    assert!((x - &D::new(6, 1)).abs() < D::new(1, 9));
    assert!((y - &D::new(8, 1)).abs() < D::new(1, 9));
    assert!((&r.multipliers[0] - &D::new(25, 1)).abs() < D::new(1, 9));
    let mut cx = Context::new(o.inner.precision)?;
    let original = disk(&mut cx, &r.point);
    let (c, row) = &original.inequalities[0];
    assert!(c < &D::ZERO);
    assert_eq!(r.inequalities, core::slice::from_ref(c));
    assert_eq!(r.value, original.value);
    assert_eq!(r.gradient, original.gradient);
    let mu = cx.div(&r.weight, &-c);
    assert_eq!(r.multipliers, core::slice::from_ref(&mu));
    assert_eq!(r.complementarity, cx.mul(&mu, c).abs());
    for ((g, d), actual) in r.gradient.iter().zip(row).zip(&r.projected_gradient) {
        let expected = cx.fma(&mu, d, g);
        assert_eq!(actual, &expected);
        assert!(actual.abs() <= r.stationarity);
    }
    assert!(r.stationarity <= o.tolerance && r.complementarity <= o.tolerance);
    Ok(())
}

#[test]
fn fixed_and_active_bounds_with_strict_slacks() -> Test {
    let r = BarrierOptions::default().minimize(
        [D::from(4), D::ONE],
        &[D::ZERO, D::from(7)],
        &[D::ONE, D::from(7)],
        |cx, [x, y]| {
            Ok(BarrierSample {
                value: cx.add(x, y),
                gradient: [D::ONE, D::ONE],
                inequalities: vec![
                    (cx.sub(x, &D::from(2)), [D::ONE, D::ZERO]),
                    (cx.sub(y, &D::from(9)), [D::ZERO, D::ONE]),
                ],
            })
        },
    )?;
    assert_eq!(r.stop, BarrierStop::Tolerance);
    assert_eq!(r.point, [D::ZERO, D::from(7)]);
    assert_eq!(r.gradient, [D::ONE, D::ONE]);
    assert_eq!(r.projected_gradient, [D::ZERO, D::ZERO]);
    assert_eq!(r.inequalities, [D::from(-2), D::from(-2)]);
    assert_eq!(r.multipliers, [D::new(5, 11), D::new(5, 11)]);
    assert_eq!(r.complementarity, r.weight);
    Ok(())
}

#[test]
fn rejected_exterior_trials_and_early_inner_stops() -> Test {
    for nonfinite in [false, true] {
        let o = BarrierOptions {
            inner: Options {
                max_line_search: 1,
                ..Default::default()
            },
            ..Default::default()
        };
        let mut points = vec![];
        let r = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
            let mut s = linear(cx, x);
            points.push(x.clone());
            s.value = cx.mul(&D::from(-3), x);
            s.gradient = [D::from(-3)];
            if nonfinite && x == &D::ONE {
                s.value = D::INFINITY;
            }
            Ok(s)
        })?;
        assert_eq!(points, [D::ZERO, D::ZERO, D::ONE, D::ZERO]);
        assert_eq!(r.stop, BarrierStop::Inner(Stop::LineSearch));
        assert_eq!(r.iterations, 1);
        assert_eq!(r.inner_iterations, 0);
        assert_eq!(r.evaluations, 4);
        assert_eq!(r.point, [D::ZERO]);
        assert_eq!(r.gradient, [D::from(-3)]);
        assert_eq!(r.inequalities, [-D::ONE]);
        assert_eq!(r.multipliers, [D::ONE]);
        assert_eq!(r.projected_gradient, [-D::ONE]);
        assert_eq!(r.stationarity, D::ONE);
    }

    let o = BarrierOptions {
        inner: Options {
            max_iterations: 0,
            ..Default::default()
        },
        initial_weight: D::new(5, 1),
        ..Default::default()
    };
    let r = o.minimize([D::ZERO], &[D::ZERO], &[D::from(2)], |cx, [x]| {
        Ok(linear(cx, x))
    })?;
    assert_eq!(r.stop, BarrierStop::Inner(Stop::Limit));
    assert_eq!(r.evaluations, 3);
    assert_eq!(r.projected_gradient, [-D::new(5, 1)]);
    assert_eq!(r.weight, r.complementarity);
    Ok(())
}

#[test]
fn reported_product_uses_the_represented_multiplier() -> Test {
    // μ=1/3 rounds to .33, so the reported product is .99 despite τ=1.
    let o = BarrierOptions {
        inner: Options {
            precision: 2,
            ..Default::default()
        },
        max_outer_iterations: 0,
        ..Default::default()
    };
    let r = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |_, _| {
        Ok(BarrierSample {
            value: D::ONE,
            gradient: [D::ZERO],
            inequalities: vec![(D::from(-3), [D::ZERO])],
        })
    })?;
    assert_eq!(r.stop, BarrierStop::OuterLimit);
    assert_eq!(r.multipliers, [D::new(33, 2)]);
    assert_eq!(r.complementarity, D::new(99, 2));
    let empty = o.minimize([D::ONE], &[D::ZERO], &[D::ONE], |_, _| {
        Ok(BarrierSample {
            value: D::ONE,
            gradient: [D::ZERO],
            inequalities: vec![],
        })
    })?;
    assert_eq!(empty.stop, BarrierStop::Tolerance);
    assert_eq!(empty.evaluations, 1);
    assert_eq!(empty.complementarity, D::ZERO);
    assert!(empty.multipliers.is_empty());
    Ok(())
}

#[test]
fn bounds_and_callback_errors() -> Test {
    let o = BarrierOptions::default();
    for (options, error) in [
        (
            BarrierOptions {
                initial_weight: D::ZERO,
                ..o.clone()
            },
            Error::Invalid,
        ),
        (
            BarrierOptions {
                tolerance: -D::ONE,
                ..o.clone()
            },
            Error::Invalid,
        ),
    ] {
        assert_eq!(
            options.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |_, _| Err(
                Error::DivisionByZero
            )),
            Err(error)
        );
    }

    let result = o.minimize([D::ZERO], &[D::ONE], &[D::from(2)], |cx, [x]| {
        Ok(linear(cx, x))
    });
    assert_eq!(result, Err(Error::Invalid));
    for (c, error) in [
        (-D::ZERO, Error::Invalid),
        (D::ONE, Error::Invalid),
        (D::NAN, Error::NonFinite),
        (
            D::from_parts(true, 1u8.into(), MAX_EXPONENT + 100)?,
            Error::Range,
        ),
        (
            D::from_parts(true, 1u8.into(), -MAX_EXPONENT - 100)?,
            Error::Range,
        ),
    ] {
        let result = o.minimize([D::ZERO], &[D::ZERO], &[D::ONE], |_, _| {
            Ok(BarrierSample {
                value: D::ZERO,
                gradient: [D::ZERO],
                inequalities: vec![(c.clone(), [D::ZERO])],
            })
        });
        assert_eq!(result, Err(error));
    }
    for (change_rows, error) in [(true, Error::Invalid), (false, Error::DivisionByZero)] {
        let result = o.minimize([D::ZERO], &[D::ZERO], &[D::from(2)], |cx, [x]| {
            let mut s = linear(cx, x);
            if x > &D::ZERO {
                if change_rows {
                    s.inequalities.clear();
                } else {
                    return Err(Error::DivisionByZero);
                }
            }
            Ok(s)
        });
        assert_eq!(result, Err(error));
    }
    Ok(())
}

#[test]
fn accepts_constraints_and_budgets_past_former_limits() -> Test {
    // 36 identical rows x - 1 <= 0 give F(x) = -x - 36τ ln(1 - x),
    // with exact central path x(τ) = 1 - 36τ and μᵢ = 1/36.
    let o = BarrierOptions {
        inner: Options {
            max_iterations: 5000,
            ..Options::default()
        },
        initial_weight: D::new(1, 2),
        max_outer_iterations: 300,
        tolerance: D::new(1, 1),
    };
    let r = o.minimize([D::ZERO], &[D::ZERO], &[D::from(2)], |cx, [x]| {
        Ok(BarrierSample {
            value: -x,
            gradient: [-D::ONE],
            inequalities: vec![(cx.sub(x, &D::ONE), [D::ONE]); 36],
        })
    })?;
    assert_eq!(r.stop, BarrierStop::Tolerance, "{r:?}");
    assert_eq!(r.inequalities.len(), 36);
    assert!((&r.point[0] + &r.weight * D::from(36) - D::ONE).abs() < D::new(1, 11));
    for mu in &r.multipliers {
        assert!((mu * D::from(36) - D::ONE).abs() < D::new(1, 10));
    }

    // Initial weight past 10^64 with zero outer steps reports exact τ = 10^70.
    let huge = BarrierOptions {
        initial_weight: D::new(1, -70),
        max_outer_iterations: 0,
        ..BarrierOptions::default()
    };
    let r = huge.minimize([D::ZERO], &[D::ZERO], &[D::from(2)], |cx, [x]| {
        Ok(linear(cx, x))
    })?;
    assert_eq!(r.stop, BarrierStop::OuterLimit);
    assert_eq!(r.weight, D::new(1, -70));
    assert_eq!(r.multipliers, [D::new(1, -70)]);
    Ok(())
}

#[test]
fn cancelling_barrier_terms_preserve_the_objective_gradient() -> Test {
    // Both slacks are one at x=0. Their weighted derivatives are
    // ±10^36, leaving the objective derivative equal to one.
    let options = BarrierOptions {
        initial_weight: D::new(1, 12),
        max_outer_iterations: 0,
        ..Default::default()
    };
    let r = options.minimize([D::ZERO], &[-D::ONE], &[D::ONE], |cx, [x]| {
        let a = D::new(1, -48);
        Ok(BarrierSample {
            value: x.clone(),
            gradient: [D::ONE],
            inequalities: vec![
                (cx.fma(&a, x, &-D::ONE), [a.clone()]),
                (cx.fma(&-&a, x, &-D::ONE), [-a]),
            ],
        })
    })?;
    assert_eq!(r.stop, BarrierStop::OuterLimit);
    assert_eq!(r.projected_gradient, [D::ONE]);
    assert_eq!(r.stationarity, D::ONE);
    Ok(())
}
