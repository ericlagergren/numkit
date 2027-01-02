//! Limited-memory BFGS, including an independent full-matrix trajectory.
#![cfg(feature = "solve")]

use numkit::{
    Context, ConversionError, Decimal as D, Rounding, Status,
    lbfgs::{Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn quadratic(c: &mut Context, [x, y, z]: &[D; 3]) -> Result<(D, [D; 3]), ConversionError> {
    let a = c.fma(&D::from(4), x, y);
    let b = c.fma(&D::from(5), y, x);
    let b = c.add(&b, z);
    let d = c.fma(&D::from(6), z, y);
    let mut f = c.mul_add_mul(x, &a, y, &b);
    f = c.fma(z, &d, &f);
    f = c.fma(&D::from(-2), x, &f);
    f = c.fma(&D::from(2), y, &f);
    f = c.fma(&D::from(-4), z, &f);
    Ok((
        c.mul(&f, &D::new(5, 1)),
        [
            c.sub(&a, &D::ONE),
            c.add(&b, &D::ONE),
            c.sub(&d, &D::from(2)),
        ],
    ))
}

#[test]
fn rational_full_matrix_reference() -> Test {
    let mut rows = 0;
    for line in include_str!("lbfgs.txt").lines() {
        rows += 1;
        let expected: Vec<D> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        let options = Options {
            precision: 64,
            history: 2,
            max_iterations: rows,
            gradient_tolerance: D::ZERO,
            max_line_search: 1,
        };
        let r = options.minimize([2, -3, 1].map(D::from), quadratic)?;
        assert_eq!(r.stop, Stop::Limit);
        assert_eq!(r.iterations, rows);
        assert_eq!(r.evaluations, u64::from(rows) + 1);
        let values = r.point.iter().chain([&r.value]).chain(&r.gradient);
        assert_eq!(expected.len(), 7);
        for (v, w) in values.zip(&expected) {
            assert!(
                (v - w).abs() < D::new(1, 45),
                "row {rows} got {v}, expected {w}"
            );
        }
    }
    assert_eq!(rows, 6);
    let r = Options::default().minimize([2, -3, 1].map(D::from), quadratic)?;
    assert!(matches!(r.stop, Stop::Tolerance | Stop::Zero), "{r:?}");
    assert!(r.gradient.iter().all(|g| g.abs() <= D::new(1, 12)));
    Ok(())
}

fn rosenbrock(c: &mut Context, [x, y]: &[D; 2]) -> Result<(D, [D; 2]), ConversionError> {
    let a = c.sub(x, &D::ONE);
    let b = c.fma(&(-x), x, y);
    let hundred_b = c.mul(&b, &D::from(100));
    let f = c.mul_add_mul(&a, &a, &hundred_b, &b);
    let dy = c.add(&hundred_b, &hundred_b);
    let t = c.fma(&(-x), &dy, &a);
    let dx = c.add(&t, &t);
    Ok((f, [dx, dy]))
}

#[test]
fn curved_rosenbrock_valley() -> Test {
    let options = Options {
        precision: 52,
        gradient_tolerance: D::new(1, 21),
        ..Options::default()
    };
    let mut calls = 0;
    let r = options.minimize([D::new(-12, 1), D::ONE], |c, x| {
        calls += 1;
        assert_eq!(c.precision(), options.precision);
        assert_eq!(c.rounding, Rounding::HalfEven);
        assert_eq!(c.status(), Status::EMPTY);
        let value = rosenbrock(c, x)?;
        c.rounding = Rounding::Down;
        c.raise(Status::INVALID_OPERATION);
        Ok(value)
    })?;
    eprintln!(
        "Rosenbrock {} iterations, {} evaluations, f={}",
        r.iterations, r.evaluations, r.value
    );
    assert!(matches!(r.stop, Stop::Tolerance | Stop::Zero), "{r:?}");
    assert_eq!(calls, r.evaluations);
    assert!(r.evaluations > u64::from(r.iterations) + 1);
    assert!(r.evaluations <= 1 + u64::from(r.iterations) * u64::from(options.max_line_search));
    assert!(
        r.gradient
            .iter()
            .all(|g| g.abs() <= options.gradient_tolerance)
    );
    assert!(r.point.iter().all(|x| (x - D::ONE).abs() < D::new(1, 18)));
    assert!(r.value >= D::ZERO && r.value < D::new(1, 38));
    let mut c = Context::new(options.precision)?;
    assert_eq!(rosenbrock(&mut c, &r.point)?, (r.value, r.gradient));
    Ok(())
}

#[test]
fn bracket_a_nonfinite_trial() -> Test {
    let mut points = Vec::new();
    let r = Options::default().minimize([D::ZERO], |c, [x]| {
        points.push(x.clone());
        if *x >= D::ONE {
            return Ok((D::INFINITY, [D::NAN]));
        }
        let d = c.sub(x, &D::new(5, 1));
        Ok((c.mul(&d, &d), [c.add(&d, &d)]))
    })?;
    assert_eq!(points, [D::ZERO, D::ONE, D::new(5, 1)]);
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.iterations, 1);
    assert_eq!(r.evaluations, 3);
    assert_eq!(r.point, [D::new(5, 1)]);
    Ok(())
}

#[test]
fn flat_objective_and_gradient_threshold() -> Test {
    let r = Options::default().minimize([D::ONE], |_, _| Ok((D::from(7), [D::ZERO])))?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.evaluations, 1);
    // A small initial slope requires expansion to pass the curvature test.
    let options = Options {
        max_iterations: 1,
        ..Options::default()
    };
    let r = options.minimize([D::new(1, 2)], |c, [x]| {
        let q = c.mul(x, x);
        Ok((c.mul(&q, &q), [c.mul(&(&q * x), &D::from(4))]))
    })?;
    assert_eq!(r.stop, Stop::Limit);
    assert!(r.evaluations > 2);
    assert!(r.value < D::new(1, 8));
    let r = options.minimize([D::ZERO], |_, _| Ok((D::ONE, [D::new(1, 12)])))?;
    assert_eq!(r.stop, Stop::Tolerance);
    assert_eq!(r.iterations, 0);
    Ok(())
}

#[test]
fn exhausted_search_retains_last_accepted_point() -> Test {
    // A linear objective decreases forever but never meets strong curvature.
    let options = Options {
        max_line_search: 4,
        ..Options::default()
    };
    let r = options.minimize([D::ZERO], |_, [x]| Ok((-x, [-D::ONE])))?;
    assert_eq!(r.stop, Stop::LineSearch);
    assert_eq!(r.point, [D::ZERO]);
    assert_eq!(r.value, D::ZERO);
    assert_eq!(r.gradient, [-D::ONE]);
    assert_eq!(r.iterations, 0);
    assert_eq!(r.evaluations, 5);
    let options = Options {
        max_iterations: 0,
        ..Options::default()
    };
    let r = options.minimize([D::ONE], |_, [x]| Ok((x.clone(), [D::ONE])))?;
    assert_eq!(r.stop, Stop::Limit);
    assert_eq!(r.evaluations, 1);
    let options = Options {
        precision: 3,
        ..Options::default()
    };
    let r = options.minimize([D::new(1, -10)], |_, [x]| Ok((x.clone(), [D::ONE])))?;
    assert_eq!(r.stop, Stop::Resolution);
    assert_eq!(r.evaluations, 1);
    Ok(())
}

#[test]
fn invalid_inputs_and_callback_errors() -> Test {
    use ConversionError::{Invalid, NonFinite, Range};
    let o = Options::default();
    assert_eq!(o.minimize([], |_, _| Err(Range)), Err(Invalid));
    for bad in [
        Options {
            precision: 0,
            ..o.clone()
        },
        Options {
            precision: Context::MAX_PRECISION + 1,
            ..o.clone()
        },
        Options {
            history: 0,
            ..o.clone()
        },
        Options {
            max_line_search: 0,
            ..o.clone()
        },
    ] {
        assert_eq!(bad.minimize([D::ONE], |_, _| Err(Invalid)), Err(Range));
    }
    #[cfg(target_pointer_width = "64")]
    assert_eq!(
        Options {
            precision: Context::MAX_PRECISION,
            ..o.clone()
        }
        .minimize([D::ONE], |_, _| Ok((D::ZERO, [D::ZERO]))),
        Err(Range)
    );
    let bad = Options {
        gradient_tolerance: -D::ONE,
        ..o.clone()
    };
    assert_eq!(bad.minimize([D::ZERO], |_, _| Err(Range)), Err(Invalid));
    assert_eq!(o.minimize([D::NAN], |_, _| Err(Invalid)), Err(NonFinite));
    assert_eq!(
        o.minimize([D::ONE], |_, _| Ok((D::ZERO, [D::INFINITY]))),
        Err(NonFinite)
    );
    assert_eq!(
        o.minimize([D::ONE], |_, _| Ok((D::NAN, [D::ZERO]))),
        Err(NonFinite)
    );
    let mut calls = 0;
    let result = o.minimize([D::ONE], |_, _| {
        calls += 1;
        if calls > 1 {
            return Err(ConversionError::DivisionByZero);
        }
        Ok((D::ONE, [D::ONE]))
    });
    assert_eq!(result, Err(ConversionError::DivisionByZero));
    assert_eq!(calls, 2);
    Ok(())
}

#[test]
fn accepts_values_past_former_limits() -> Test {
    // 70 coordinates (> 64), history > 32, max_line_search > 64.
    let start: [D; 70] = core::array::from_fn(|i| D::from(i as i32 + 2));
    let options = Options {
        history: 40,
        max_line_search: 80,
        max_iterations: 8,
        gradient_tolerance: D::new(1, 20),
        ..Options::default()
    };
    let r = options.minimize(start, |cx, x| {
        let mut value = D::ZERO;
        let mut gradient = core::array::from_fn(|_| D::ZERO);
        for (i, (coord, g)) in x.iter().zip(&mut gradient).enumerate() {
            let d = cx.sub(coord, &D::from(i as i32));
            value = cx.fma(&d, &d, &value);
            *g = cx.add(&d, &d);
        }
        Ok((value, gradient))
    })?;
    assert!(matches!(r.stop, Stop::Zero | Stop::Tolerance), "{r:?}");
    for (i, coord) in r.point.iter().enumerate() {
        assert!((coord - D::from(i as i32)).abs() < D::new(1, 18));
    }
    // Wide coefficient (> 4,096 digits) and precision > 4,096.
    let wide_start: D = format!("2{}1", "0".repeat(4095)).parse()?;
    let high = Options {
        precision: 4100,
        history: 40,
        max_line_search: 80,
        max_iterations: 4,
        gradient_tolerance: D::new(1, 20),
    };
    let r = high.minimize([wide_start.clone()], |cx, [x]| {
        let d = cx.sub(x, &wide_start);
        Ok((cx.mul(&d, &d), [cx.add(&d, &d)]))
    })?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.point, [wide_start]);
    // Huge exponent span (> 65,536 places) in the dot product succeeds
    // instead of returning Range; constant objective stops at LineSearch.
    let r = Options {
        max_iterations: 1,
        ..Options::default()
    }
    .minimize([D::ONE, D::ONE], |_, _| {
        Ok((D::ONE, [D::new(1, -40_000), D::ONE]))
    })?;
    assert_eq!(r.stop, Stop::LineSearch);
    Ok(())
}

#[test]
fn wolfe_tests_reject_improving_trials() -> Test {
    let o = Options {
        max_iterations: 1,
        ..Options::default()
    };
    // Both cubics a x³ + b x² − x improve on f(0) at the full step.
    // The first gives f(1) = −0.00001 and f′(1) = 0, failing Armijo.
    // The second gives f(1) = −0.025 and f′(1) = 0.95, failing curvature.
    for (a, b) in [
        (D::new(-99998, 5), D::new(199997, 5)),
        (D::ZERO, D::new(975, 3)),
    ] {
        let mut probes = Vec::new();
        let r = o.minimize([D::ZERO], |c, [x]| {
            probes.push(x.clone());
            let t = c.fma(&a, x, &b);
            let t = c.fma(&t, x, &(-D::ONE));
            let value = c.mul(&t, x);
            let k = c.mul(&a, &D::from(3));
            let m = c.add(&b, &b);
            let g = c.fma(&k, x, &m);
            Ok((value, [c.fma(&g, x, &(-D::ONE))]))
        })?;
        assert_eq!(probes, [D::ZERO, D::ONE, D::new(5, 1)]);
        assert_eq!(r.stop, Stop::Limit);
        assert_eq!(r.iterations, 1);
        assert_eq!(r.point, [D::new(5, 1)]);
    }
    Ok(())
}
