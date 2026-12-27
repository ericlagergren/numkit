//! Analytic integral enclosures, callback contracts and stopping reasons.
#![cfg(feature = "alloc")]

use numkit::{Ball, Context, ConversionError, Decimal, IntegralStop, Interval};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn cubic_budget_and_analytic_bound() -> Result {
    // ∫ x³ dx on [-1,2] equals 15/4. Check every intermediate enclosure,
    // including exhausted budgets, with a deliberately coarse range context.
    let domain = Interval::new((-1).into(), 2.into())?;
    let mut cx = Context::new(3)?;
    let mut previous = None;
    for limit in [0, 1, 2, 3, 8, 32, 128] {
        let mut calls = 0;
        let r = domain.integrate_range(&Decimal::ZERO, limit, |x| {
            calls += 1;
            x.square_with(&mut cx)?.mul_with(x, &mut cx)
        })?;
        assert_eq!(r.stop, IntegralStop::Limit);
        assert_eq!(r.splits, limit);
        assert_eq!(calls, limit * 2 + 1);
        assert!(r.enclosure.contains(Decimal::new(375, 2)));
        if let Some(outer) = previous {
            let outer: Interval<Decimal> = outer;
            assert!(outer.encloses(r.enclosure.clone()));
        }
        let ball = Ball::from_interval_with(r.enclosure.clone(), &mut cx)?;
        assert!(ball.interval_with(&mut cx)?.encloses(r.enclosure.clone()));
        previous = Some(r.enclosure);
    }
    Ok(())
}

#[test]
fn widest_contribution_first_and_exact_tolerance() -> Result {
    let domain = Interval::new(Decimal::ZERO, Decimal::ONE)?;
    let mut cx = Context::new(8)?;
    let mut panels = Vec::new();
    let r = domain.integrate_range(&Decimal::new(3125, 4), 2, |x| {
        panels.push(x.clone());
        x.square_with(&mut cx)
    })?;
    // Right half contributes 3/8 uncertainty, left contributes 1/8.
    assert_eq!(
        panels[3],
        Interval::new(Decimal::new(5, 1), Decimal::new(75, 2))?
    );
    assert_eq!(r.splits, 2);
    assert_eq!(r.stop, IntegralStop::Tolerance);
    assert_eq!(r.enclosure.width_with(&mut cx)?, Decimal::new(3125, 4));
    let three = Interval::singleton(Decimal::from(3))?;
    assert!(
        r.enclosure
            .mul_with(&three, &mut cx)?
            .contains(Decimal::ONE)
    );
    Ok(())
}

#[test]
fn exact_constant_and_singleton() -> Result {
    let domain = Interval::new((-10).into(), 4.into())?;
    let r = domain.integrate_range(&Decimal::ZERO, 0, |_| Interval::singleton((-3).into()))?;
    assert_eq!(r.stop, IntegralStop::Tolerance);
    assert_eq!(r.enclosure, Interval::singleton((-42).into())?);
    let point = Interval::singleton(Decimal::ONE)?;
    let r = point.integrate_range(&Decimal::ZERO, 4, |_| Err(ConversionError::Invalid))?;
    assert_eq!(r.enclosure, Interval::singleton(Decimal::ZERO)?);
    assert_eq!(r.stop, IntegralStop::Tolerance);
    Ok(())
}

#[test]
fn bad_ranges_and_tolerances() -> Result {
    let d = Interval::new(Decimal::ZERO, Decimal::ONE)?;
    for (tol, err) in [
        (-Decimal::ONE, ConversionError::Invalid),
        (Decimal::INFINITY, ConversionError::NonFinite),
        (Decimal::NAN, ConversionError::NonFinite),
    ] {
        assert_eq!(d.integrate_range(&tol, 1, |x| Ok(x.clone())), Err(err));
    }
    assert_eq!(
        d.integrate_range(&Decimal::ZERO, 1, |_| Err(ConversionError::DivisionByZero)),
        Err(ConversionError::DivisionByZero)
    );
    let inconsistent = d.integrate_range(&Decimal::ZERO, 1, |x| {
        if *x == d {
            Ok(x.clone())
        } else {
            Interval::singleton(2.into())
        }
    });
    assert_eq!(inconsistent, Err(ConversionError::Invalid));
    Ok(())
}
