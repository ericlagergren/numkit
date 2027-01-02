//! Trial selection and stopping contracts for the safeguarded solvers.
#![cfg(feature = "solve")]

use numkit::{BrentStop, ConversionError, Decimal as D, Interval, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn distinct_interpolants() -> Test {
    // From 1 and 2 for x² − 2 the first trials are 4/3, 3/2 and 7/5.
    let mut secant = Vec::new();
    let r = D::secant(D::ONE, D::from(2), 8, &D::ZERO, 2, |_, x| {
        secant.push(x.clone());
        Ok(x * x - D::from(2))
    })?;
    // The next secant uses 1 and 4/3, both with negative residual.
    // Its intersection tends to 10/7. Regula falsi would give 7/5.
    assert_eq!(
        secant,
        [D::ONE, D::from(2), D::new(13333333, 7), D::new(14285714, 7)]
    );
    assert_eq!(r.stop, BrentStop::Limit);
    let n = D::newton(D::ONE, D::from(2), 8, &D::ZERO, 1, |_, x| {
        Ok((x * x - D::from(2), x + x))
    })?;
    assert_eq!(n.estimate, D::new(15, 1));
    let h = D::halley(D::ONE, D::from(2), 8, &D::ZERO, 1, |_, x| {
        Ok((x * x - D::from(2), x + x, D::from(2)))
    })?;
    assert_eq!(h.estimate, D::new(14, 1));
    assert_eq!(h.residual, D::new(-4, 2));
    Ok(())
}

#[test]
fn independently_bounded_root() -> Test {
    // floor(10^60 sqrt(2)) by integer square root. Check the entire
    // output interval with exact decimal squares, independent of steps.
    let lo: D = "1.414213562373095048801688724209698078569671875376948073176679".parse()?;
    let hi = &lo + D::new(1, 60);
    let two = D::from(2);
    assert!(&lo * &lo < two && &hi * &hi > two);
    let tol = D::new(1, 55);
    for r in [
        D::secant(D::ZERO, D::from(3), 64, &tol, 250, |_, x| Ok(x * x - &two))?,
        D::newton(D::ZERO, D::from(3), 64, &tol, 250, |_, x| {
            Ok((x * x - &two, x + x))
        })?,
        D::halley(D::ZERO, D::from(3), 64, &tol, 250, |_, x| {
            Ok((x * x - &two, x + x, two.clone()))
        })?,
    ] {
        assert_eq!(r.stop, BrentStop::Tolerance);
        let (a, b) = r.bracket.as_bounds();
        assert!(a * a < two && b * b > two);
        assert!(a < &hi && b > &lo && b - a <= tol);
        assert_eq!(r.residual, &r.estimate * &r.estimate - &two);
        assert!(a == &r.estimate || b == &r.estimate);
        assert!(r.residual.abs() <= (a * a - &two).abs());
        assert!(r.residual.abs() <= (b * b - &two).abs());
    }
    Ok(())
}

#[test]
fn midpoint_and_progress_safeguards() -> Test {
    // Zero derivative, a step outside the interval, and a rounded
    // endpoint all force the same bisection.
    for d in [D::ZERO, D::new(1, 3), D::from(-1), D::new(1, -25)] {
        let r = D::newton(D::ONE, D::from(5), 16, &D::ZERO, 1, |_, x| {
            Ok((x - D::from(2), d.clone()))
        })?;
        assert_eq!(r.bracket, Interval::new(D::ONE, D::from(3))?);
    }
    // f(0) = -1, f'(0) = 1 and f''(0) = -2 make the denominator zero.
    let r = D::halley(D::ZERO, D::from(4), 16, &D::ZERO, 1, |_, x| {
        let x2 = x * x;
        Ok((
            &x2 * x - &x2 + x - D::ONE,
            &x2 * D::from(3) - (x + x) + D::ONE,
            x * D::from(6) - D::from(2),
        ))
    })?;
    assert_eq!(r.bracket, Interval::new(D::ZERO, D::from(2))?);
    // A bad derivative moves only a tenth of the distance to 3.
    // Force bisection after two slow trials even though a third would fit.
    let mut xs = Vec::new();
    D::newton(D::ZERO, D::from(10), 12, &D::ZERO, 3, |_, x| {
        xs.push(x.clone());
        Ok((x - D::from(3), D::from(10)))
    })
    .map(drop)?;
    assert_eq!(
        xs,
        [
            D::ZERO,
            D::from(10),
            D::new(3, 1),
            D::new(57, 2),
            D::new(5285, 3)
        ]
    );
    Ok(())
}

#[test]
fn budget_and_fresh_contexts() -> Test {
    let mut calls = 0;
    let r = D::newton(-D::ONE, D::from(3), 22, &D::ZERO, 1, |cx, x| {
        calls += 1;
        assert_eq!(cx.precision(), 22);
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(cx.rounding, Rounding::HalfEven);
        cx.raise(Status::INEXACT);
        cx.rounding = Rounding::Floor;
        Ok((x.clone(), D::ONE))
    })?;
    assert_eq!(calls, 3);
    assert_eq!(r.stop, BrentStop::Zero);
    assert_eq!(r.iterations, 1);
    assert_eq!(r.bracket, Interval::singleton(D::ZERO)?);
    let r = D::secant(D::ONE, D::ONE, 10, &D::ZERO, 0, |_, _| Ok(D::ZERO))?;
    assert_eq!(r.iterations, 0);
    let r = D::secant(D::ONE, D::new(11, 1), 2, &D::ZERO, 5, |_, x| {
        Ok(x - D::new(105, 2))
    })?;
    assert_eq!(r.stop, BrentStop::Resolution);
    let r = D::secant(D::ONE, D::new(2049, 3), 2, &D::ONE, 0, |_, x| {
        Ok(x - D::new(15, 1))
    })?;
    assert_eq!(r.stop, BrentStop::Limit);
    let large: D = "9e999999999999999999".parse()?;
    let r = D::secant(-&large, large, 20, &D::ZERO, 1, |_, x| Ok(x.clone()))?;
    assert_eq!(r.stop, BrentStop::Zero);
    Ok(())
}

#[test]
fn callback_and_argument_errors() {
    use ConversionError::{DivisionByZero, Invalid, NonFinite, Range};
    for (a, b, p, t, e) in [
        (D::ONE, D::ZERO, 20, D::ZERO, Invalid),
        (D::ZERO, D::ONE, 20, -D::ONE, Invalid),
        (D::ZERO, D::ONE, 0, D::ZERO, Range),
        (D::ZERO, D::INFINITY, 20, D::ZERO, NonFinite),
    ] {
        assert_eq!(D::newton(a, b, p, &t, 5, |_, _| panic!()), Err(e));
    }
    assert_eq!(
        D::halley(D::ZERO, D::ONE, 20, &D::ZERO, 1, |_, x| Ok((
            x.clone(),
            D::ONE,
            D::NAN
        ))),
        Err(NonFinite)
    );
    assert_eq!(
        D::newton(D::ONE, D::from(2), 10, &D::ZERO, 1, |_, x| Ok((
            x.clone(),
            D::ONE
        ))),
        Err(Invalid)
    );
    assert_eq!(
        D::secant(-D::ONE, D::ONE, 20, &D::ZERO, 1, |_, x| if x.is_zero() {
            Err(DivisionByZero)
        } else {
            Ok(x.clone())
        }),
        Err(DivisionByZero)
    );
}
