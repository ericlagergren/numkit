//! Objective values, search intervals and evaluation budgets for Brent minimization.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Interval, MAX_PRECISION, MinimumStop, Rounding, Status,
};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn parabola_and_budget() -> Test {
    let mut previous = Interval::new(D::ZERO, D::from(10))?;
    let target = D::from(3);
    for n in 0..=5 {
        let mut seen = Vec::new();
        let result = D::brent_minimize(D::ZERO, D::from(10), 60, &D::ZERO, n, |cx, x| {
            assert!(!seen.contains(x));
            seen.push(x.clone());
            let dx = cx.sub(x, &target);
            Ok(cx.mul(&dx, &dx))
        })?;
        assert_eq!(result.stop, MinimumStop::Limit);
        assert_eq!(result.iterations, n);
        assert_eq!(seen.len(), n as usize + 2);
        assert!(previous.encloses(result.bracket.clone()));
        assert!(result.bracket.contains(target.clone()));
        assert!(result.bracket.contains(result.estimate.clone()));
        let best = seen
            .into_iter()
            .map(|x| (x - &target).abs())
            .reduce(|a, b| if a < b { a } else { b })
            .ok_or("no calls")?;
        assert_eq!((&result.estimate - &target).abs(), best);
        if n >= 2 {
            // A single parabolic fit after the first golden-section step.
            assert_eq!(result.estimate, target);
            assert!(result.value.is_zero());
        }
        previous = result.bracket;
    }
    let tol = D::new(1, 36);
    let r = D::brent_minimize(D::ZERO, D::from(10), 60, &tol, 8, |cx, x| {
        let dx = cx.sub(x, &target);
        Ok(cx.mul(&dx, &dx))
    })?;
    assert_eq!(r.stop, MinimumStop::Tolerance, "{r:?}");
    assert!(r.bracket.contains(target));
    assert!(r.bracket.width_with(&mut Context::new(65)?)? <= tol);
    Ok(())
}

#[test]
fn nonlinear_and_nonsmooth_minima() -> Test {
    let tol = D::new(1, 28);
    let two = D::from(2);
    // On [0, 3] the square of x² - 2 decreases up to sqrt(2), then increases.
    let r = D::brent_minimize(D::ZERO, D::from(3), 52, &tol, 100, |cx, x| {
        let dx = cx.fma(x, x, &(-&two));
        Ok(cx.mul(&dx, &dx))
    })?;
    assert_eq!(r.stop, MinimumStop::Tolerance, "{r:?}");
    let (lo, hi) = r.bracket.as_bounds();
    // Check against the exact squared endpoints, with no square-root call.
    assert!(lo * lo <= two && hi * hi >= two, "{r:?}");
    assert!(r.bracket.width_with(&mut Context::new(55)?)? <= tol);
    let mut cx = Context::new(52)?;
    let dx = cx.fma(&r.estimate, &r.estimate, &(-&two));
    assert_eq!(r.value, cx.mul(&dx, &dx));

    let kink = D::new(-314159, 5);
    let r = D::brent_minimize(D::from(-7), D::from(5), 42, &tol, 200, |cx, x| {
        Ok(cx.sub(x, &kink).abs())
    })?;
    assert_eq!(r.stop, MinimumStop::Tolerance, "{r:?}");
    assert!(r.bracket.contains(kink));
    assert!(r.value <= tol);
    Ok(())
}

#[test]
fn endpoints_flat_minima_and_fresh_contexts() -> Test {
    for (lo, hi, direction, target) in
        [(-2, 5, 1, -2), (-2, 5, -1, 5), (-2, 5, 0, -2), (4, 4, 1, 4)]
    {
        let mut calls = 0;
        let tol = D::new(1, 15);
        let r = D::brent_minimize(D::from(lo), D::from(hi), 24, &tol, 100, |cx, x| {
            assert_eq!(cx.precision(), 24);
            assert_eq!(cx.status(), Status::EMPTY);
            assert_eq!(cx.rounding, Rounding::HalfEven);
            assert!(*x >= D::from(lo) && *x <= D::from(hi));
            calls += 1;
            cx.rounding = Rounding::Floor;
            cx.raise(Status::INEXACT);
            Ok(x * D::from(direction))
        })?;
        assert_eq!(r.stop, MinimumStop::Tolerance, "{r:?}");
        assert_eq!(calls, r.iterations + if lo == hi { 1 } else { 2 });
        assert_eq!(r.estimate, D::from(target));
        assert_eq!(r.value, D::from(direction * target));
        assert!(r.bracket.contains(r.estimate));
        assert!(r.bracket.width_with(&mut Context::new(28)?)? <= tol);
    }
    // The minimum occupies [-1, 1].
    let r = D::brent_minimize(D::from(-3), D::from(4), 24, &D::new(1, 12), 100, |_, x| {
        Ok(if x.abs() <= D::ONE {
            D::ZERO
        } else {
            x.abs() - D::ONE
        })
    })?;
    assert_eq!(r.stop, MinimumStop::Tolerance);
    assert!(r.estimate.abs() <= D::ONE);
    assert!(r.value.is_zero());
    Ok(())
}

#[test]
fn width_resolution_and_extremes() -> Test {
    for (hi, stop) in [
        (D::from(2), MinimumStop::Tolerance),
        (D::new(2049, 3), MinimumStop::Limit),
    ] {
        let r = D::brent_minimize(D::ONE, hi, 2, &D::ONE, 0, |_, x| Ok(x.clone()))?;
        assert_eq!(r.stop, stop);
    }
    // There is no representable interior point at two significant digits.
    let r = D::brent_minimize(D::ONE, D::new(11, 1), 2, &D::ZERO, 10, |_, x| Ok(x.clone()))?;
    assert_eq!(r.stop, MinimumStop::Resolution);
    assert_eq!(r.iterations, 0);
    // A direct calculation of the interval width overflows.
    let large = "9e999999999999999999".parse::<D>()?;
    let r = D::brent_minimize(-&large, large.clone(), 18, &D::ZERO, 4, |_, x| {
        assert!(x.is_finite() && x.abs() <= large);
        Ok(x.abs())
    })?;
    assert_eq!(r.stop, MinimumStop::Limit);
    assert_eq!(r.iterations, 4);
    assert!(r.bracket.contains(D::ZERO));
    Ok(())
}

#[test]
fn invalid_inputs_and_callback_errors() {
    use ConversionError::{DivisionByZero, Invalid, NonFinite, Range};
    for (lo, hi, p, tol, err) in [
        (D::ONE, D::ZERO, 20, D::ZERO, Invalid),
        (D::ZERO, D::ONE, 20, -D::ONE, Invalid),
        (D::ZERO, D::ONE, 0, D::ZERO, Range),
        (D::ZERO, D::ONE, MAX_PRECISION + 1, D::ZERO, Range),
        (D::NAN, D::ONE, 20, D::ZERO, NonFinite),
        (D::ZERO, D::INFINITY, 20, D::ZERO, NonFinite),
        (D::ZERO, D::ONE, 20, D::NAN, NonFinite),
    ] {
        let mut calls = 0;
        let r = D::brent_minimize(lo, hi, p, &tol, 10, |_, _| {
            calls += 1;
            Ok(D::ONE)
        });
        assert_eq!(r, Err(err));
        assert_eq!(calls, 0);
    }
    for (bad, err) in [
        (Ok(D::NAN), NonFinite),
        (Ok(D::INFINITY), NonFinite),
        (Err(DivisionByZero), DivisionByZero),
    ] {
        for fail in 1..=3 {
            let mut calls = 0;
            let r = D::brent_minimize(D::ZERO, D::ONE, 20, &D::ZERO, 10, |_, x| {
                calls += 1;
                if calls == fail {
                    bad.clone()
                } else {
                    Ok(x.clone())
                }
            });
            assert_eq!(r, Err(err));
            assert_eq!(calls, fail);
        }
    }
}
