//! Box-constrained optimization checked against independent dense models.
#![cfg(feature = "solve")]
use numkit::{
    Context, ConversionError as Error, Decimal as D, Rounding, Status,
    lbfgs::{Options, Stop},
};

type Test = Result<(), Box<dyn std::error::Error>>;

fn quadratic(cx: &mut Context, x: &[D; 4]) -> Result<(D, [D; 4]), Error> {
    with_cost(cx, x, [-4, -4, 8, 5])
}

fn with_cost(cx: &mut Context, x: &[D; 4], cost: [i32; 4]) -> Result<(D, [D; 4]), Error> {
    let rows = [[4, 1, 0, 0], [1, 5, 1, 0], [0, 1, 6, 1], [0, 0, 1, 5]];
    let mut f = D::ZERO;
    let mut gradient = cost.map(D::from);
    for ((g, row), v) in gradient.iter_mut().zip(rows).zip(x) {
        let hx = row
            .iter()
            .zip(x)
            .fold(D::ZERO, |sum, (&a, u)| cx.fma(&D::from(a), u, &sum));
        let term = cx.fma(&hx, &D::new(5, 1), g);
        f = cx.fma(v, &term, &f);
        *g = cx.add(g, &hx);
    }
    Ok((f, gradient))
}

#[test]
fn subspace_step_reaches_first_bound() -> Test {
    let lower = [-1, 0, -1, 1].map(D::from);
    let upper = [1, 1, 0, 1].map(D::from);
    let options = Options {
        max_iterations: 2,
        ..Options::default()
    };
    let r = options.minimize_bounded([1, 0, 0, 1].map(D::from), &lower, &upper, |cx, x| {
        with_cost(cx, x, [-1, -4, 0, 5])
    })?;
    // From (0,1/2,−1/2,1) the full three-coordinate solve crosses
    // y=1. Only 525903/4337467 of the correction is feasible.
    let [x, y, z, w] = r.point;
    assert_eq!(r.stop, Stop::Limit);
    assert_eq!(r.evaluations, 4);
    assert_eq!((y, w), (D::ONE, D::ONE));
    let d = D::from(4337467);
    assert!((x * &d - D::from(468362)).abs() < D::new(1, 24));
    assert!((z * &d + D::from(601819)).abs() < D::new(1, 24));
    Ok(())
}

#[test]
fn dense_reference_and_active_optimum() -> Test {
    let lower = [-1, 0, -1, 1].map(D::from);
    let upper = [1, 1, 0, 1].map(D::from);
    let start = [-2, -2, 2, 9].map(D::from);
    let mut options = Options {
        precision: 64,
        history: 2,
        gradient_tolerance: D::ZERO,
        ..Options::default()
    };
    let mut rows = 0;
    for line in include_str!("lbfgs_bounded.txt").lines() {
        let values: Vec<D> = line
            .split_whitespace()
            .map(str::parse)
            .collect::<Result<_, _>>()?;
        rows += 1;
        options.max_iterations = rows;
        let r = options.minimize_bounded(start.clone(), &lower, &upper, quadratic)?;
        assert_eq!(r.stop, Stop::Limit);
        assert_eq!(r.iterations, rows);
        assert_eq!(values.len(), 10);
        let calls = D::from(r.evaluations);
        for (a, b) in [&calls]
            .into_iter()
            .chain(&r.point)
            .chain([&r.value])
            .chain(&r.gradient)
            .zip(values)
        {
            assert!(
                (a - &b).abs() < D::new(1, 44),
                "row {rows} got {a}, expected {b}"
            );
        }
    }
    assert_eq!(rows, 6);
    options.max_iterations = 128;
    options.gradient_tolerance = D::new(1, 22);
    let mut calls = 0;
    let r = options.minimize_bounded(start, &lower, &upper, |cx, x| {
        if calls == 0 {
            assert_eq!(*x, [-1, 0, 0, 1].map(D::from));
        }
        assert!(
            x.iter()
                .zip(&lower)
                .zip(&upper)
                .all(|((v, lo), hi)| lo <= v && v <= hi)
        );
        calls += 1;
        assert_eq!(cx.rounding, Rounding::HalfEven);
        assert_eq!(cx.status(), Status::EMPTY);
        let sample = quadratic(cx, x)?;
        cx.rounding = Rounding::Floor;
        cx.raise(Status::INVALID_OPERATION);
        Ok(sample)
    })?;
    assert_eq!(r.evaluations, calls);
    assert!(matches!(r.stop, Stop::Zero | Stop::Tolerance), "{r:?}");
    // 4x+y=4 and x+5y=5 on z=−1, w=1.
    let [x, y, z, w] = &r.point;
    assert!((x * &D::from(19) - D::from(15)).abs() < D::new(1, 20));
    assert!((y * &D::from(19) - D::from(16)).abs() < D::new(1, 20));
    assert_eq!(z, &-D::ONE);
    assert_eq!(w, &D::ONE);
    let [_, _, gz, gw] = &r.gradient;
    assert!(gz > &D::from(3));
    assert_eq!(gw, &D::from(9));
    assert!(
        r.projected_gradient
            .iter()
            .all(|g| g.abs() <= options.gradient_tolerance)
    );
    Ok(())
}

#[test]
fn tied_breakpoints_and_fixed_bounds() -> Test {
    let lower = [-3, -1, -2, 7].map(D::from);
    let upper = [2, 5, 2, 7].map(D::from);
    let mut points = Vec::new();
    let r = Options::default().minimize_bounded(
        [0, 0, 0, 0].map(D::from),
        &lower,
        &upper,
        |cx, x| {
            points.push(x.clone());
            // x and y hit opposite bounds simultaneously at t=1/2.
            let g = [-4, 2, -3, 1].map(D::from);
            let f = x.iter().zip(&g).fold(D::ZERO, |f, (x, g)| cx.fma(x, g, &f));
            Ok((f, g))
        },
    )?;
    assert_eq!(
        points,
        [[0, 0, 0, 7].map(D::from), [2, -1, 2, 7].map(D::from)]
    );
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.evaluations, 2);
    assert_eq!(r.gradient, [-4, 2, -3, 1].map(D::from));
    assert!(r.projected_gradient.iter().all(D::is_zero));
    Ok(())
}

#[test]
fn projection_tolerance_and_exact_endpoints() -> Test {
    let o = Options {
        precision: 2,
        ..Options::default()
    };
    let narrow = [D::new(1234567, 6)];
    let r = o.minimize_bounded([D::from(8)], &narrow, &narrow, |_, [x]| {
        Ok((x.clone(), [D::ONE]))
    })?;
    assert_eq!(r.point, narrow);
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.iterations, 0);
    let near = D::new(1, 13);
    let r = o.minimize_bounded([near.clone()], &[D::ZERO], &[D::ONE], |_, [x]| {
        Ok((x.clone(), [D::ONE]))
    })?;
    assert_eq!(r.projected_gradient, [near]);
    assert_eq!(r.stop, Stop::Tolerance);
    let r = o.minimize_bounded([D::new(1, -10)], &[D::ZERO], &[D::new(2, -10)], |_, [x]| {
        Ok((x.clone(), [D::ONE]))
    })?;
    assert_eq!(r.stop, Stop::Resolution);
    assert_eq!(r.evaluations, 1);
    Ok(())
}

#[test]
fn armijo_backtracks_and_preserves_cached_values() -> Test {
    let mut calls = Vec::new();
    let o = Options {
        max_iterations: 1,
        ..Options::default()
    };
    let r = o.minimize_bounded([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
        calls.push(x.clone());
        if x == &D::ONE {
            return Ok((D::INFINITY, [D::NAN]));
        }
        let y = cx.sub(x, &D::new(5, 1));
        Ok((cx.mul(&y, &y), [cx.add(&y, &y)]))
    })?;
    assert_eq!(calls, [D::ZERO, D::ONE, D::new(5, 1)]);
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.evaluations, 3);
    let o = Options {
        max_line_search: 1,
        ..o
    };
    // f(x)=0.99999x²−x improves at x=1 but fails sufficient decrease.
    let r = o.minimize_bounded([D::ZERO], &[D::ZERO], &[D::ONE], |cx, [x]| {
        let y = cx.mul(&D::new(99999, 5), x);
        let f = cx.fma(&y, x, &-x);
        Ok((f, [cx.fma(&D::from(2), &y, &-D::ONE)]))
    })?;
    assert_eq!(r.stop, Stop::LineSearch);
    assert_eq!(r.point, [D::ZERO]);
    assert_eq!(r.gradient, [-D::ONE]);
    assert_eq!(r.value, D::ZERO);
    assert_eq!(r.evaluations, 2);
    Ok(())
}

#[test]
fn validation_and_callbacks() -> Test {
    let o = Options::default();
    for (lo, hi, error) in [
        (D::ONE, D::ZERO, Error::Invalid),
        (D::NAN, D::ONE, Error::NonFinite),
        (D::ZERO, D::INFINITY, Error::NonFinite),
    ] {
        let mut called = false;
        let result = o.minimize_bounded([D::ONE], &[lo], &[hi], |_, _| {
            called = true;
            Err(Error::Invalid)
        });
        assert_eq!(result, Err(error));
        assert!(!called);
    }
    assert_eq!(
        o.minimize_bounded([], &[], &[], |_, _| Err(Error::Range)),
        Err(Error::Invalid)
    );
    let large: D = "9".repeat(4097).parse()?;
    let r = o.minimize_bounded([D::ONE], &[D::ZERO], &[large], |_, [x]| {
        Ok((x.clone(), [D::ONE]))
    })?;
    assert_eq!(r.stop, Stop::Zero);
    assert_eq!(r.point, [D::ZERO]);
    let wide_start: [D; 70] = core::array::from_fn(|_| D::ONE);
    let lower: [D; 70] = core::array::from_fn(|_| D::ZERO);
    let upper: [D; 70] = core::array::from_fn(|_| D::from(2));
    let r = o.minimize_bounded(wide_start, &lower, &upper, |cx, x| {
        let value = x.iter().fold(D::ZERO, |acc, v| cx.add(&acc, v));
        Ok((value, core::array::from_fn(|_| D::ONE)))
    })?;
    assert_eq!(r.stop, Stop::Zero);
    assert!(r.point.iter().all(D::is_zero));
    assert_eq!(
        o.minimize_bounded([D::NAN], &[D::ZERO], &[D::ONE], |_, _| Err(Error::Invalid)),
        Err(Error::NonFinite)
    );
    assert_eq!(
        o.minimize_bounded([D::ONE], &[D::ZERO], &[D::ONE], |_, _| Ok((
            D::ZERO,
            [D::INFINITY]
        ))),
        Err(Error::NonFinite)
    );
    let mut calls = 0;
    let result = o.minimize_bounded([D::ONE], &[D::ZERO], &[D::ONE], |_, _| {
        calls += 1;
        if calls > 1 {
            return Err(Error::DivisionByZero);
        }
        Ok((D::ONE, [D::ONE]))
    });
    assert_eq!(result, Err(Error::DivisionByZero));
    assert_eq!(calls, 2);
    let o = Options {
        max_iterations: 0,
        ..o
    };
    let r = o.minimize_bounded([D::ZERO], &[D::ONE], &[D::from(3)], |_, [x]| {
        Ok((-x, [-D::ONE]))
    })?;
    assert_eq!(r.stop, Stop::Limit);
    assert_eq!(r.point, [D::ONE]);
    assert_eq!(r.evaluations, 1);
    Ok(())
}
