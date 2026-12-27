//! Exact comparisons and directed bounds on closed decimal balls.
#![cfg(feature = "alloc")]

use numkit::{Ball, Context, ConversionError, Decimal, Interval, Rational, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

/// Compare a pair of decimal endpoints against exact rational extrema.
fn verify(bounds: Interval<Decimal>, left: &Rational, right: &Rational, exact: bool) -> Test {
    let (a, b) = bounds.as_bounds();
    let (lo, hi) = (a.to_rational()?, b.to_rational()?);
    if exact {
        assert_eq!((&lo, &hi), (left, right));
    } else {
        assert!(&lo <= left && right <= &hi, "{bounds} vs [{left}, {right}]");
    }
    Ok(())
}

#[test]
fn rational_endpoints() -> Test {
    let mut cases = Vec::new();
    for n in [-20, -9, -1, 0, 1, 9, 20] {
        for m in [0, 1, 5, 10, 25, 115] {
            let c = Rational::new(n, 8)?;
            let r = Rational::new(m, 40)?;
            let ball = Ball::new(c.to_decimal_exact()?, r.to_decimal_exact()?)?;
            cases.push((ball, &c - &r, &c + &r));
        }
    }
    for (a, al, au) in &cases {
        for (b, bl, bu) in &cases {
            let (left, right) = (al.max(bl), au.min(bu));
            let common = left <= right;
            assert_eq!(a.contains_ball(b), al <= bl && bu <= au, "{a} vs {b}");
            assert_eq!(a.overlaps(b), common, "{a} vs {b}");
            for (mut cx, exact) in [(Context::new(2)?, false), (Context::UNLIMITED, true)] {
                verify(a.hull_with(b, &mut cx)?, al.min(bl), au.max(bu), exact)?;
                let overlap = a.intersection_with(b, &mut cx)?;
                assert_eq!(overlap.is_some(), common);
                if let Some(bounds) = overlap {
                    verify(bounds, left, right, exact)?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn compare_before_rounding() -> Test {
    let ball = |n| Ball::new(Decimal::new(n, 3), Decimal::new(1, 3));
    let (a, touch, apart) = (ball(1004)?, ball(1006)?, ball(1008)?);
    let mut cx = Context::new(3)?.with_rounding(Rounding::Down);
    assert_eq!(a.interval_with(&mut cx)?, apart.interval_with(&mut cx)?);
    cx.clear_status();
    cx.raise(Status::SUBNORMAL);
    cx.traps = Status::INEXACT;
    assert!(!a.overlaps(&apart));
    assert!(!a.contains_ball(&apart));
    assert_eq!(a.intersection_with(&apart, &mut cx)?, None);
    assert_eq!(cx.status(), Status::SUBNORMAL);

    // The sole common value 1.005 needs four significant digits.
    assert!(a.overlaps(&touch));
    let rounded = Interval::new(Decimal::ONE, Decimal::new(101, 2))?;
    assert_eq!(a.intersection_with(&touch, &mut cx)?, Some(rounded));
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(
        cx.status(),
        Status::SUBNORMAL | Status::INEXACT | Status::ROUNDED
    );
    Ok(())
}

#[test]
fn sparse_exponents_and_signed_zero() -> Test {
    let huge: Decimal = "1e1000000000000".parse()?;
    let tiny: Decimal = "1e-1000000000000".parse()?;
    let positive = Ball::new(huge.clone(), huge.clone())?;
    let negative = Ball::new(-&tiny, tiny.clone())?;
    let zero = Ball::new(-Decimal::ZERO, -Decimal::ZERO)?;
    assert!(positive.contains_ball(&zero));
    assert!(negative.contains_ball(&zero));
    assert!(positive.overlaps(&negative));
    assert!(!positive.contains_ball(&negative));
    let mut cx = Context::UNLIMITED;
    assert_eq!(
        positive.intersection_with(&negative, &mut cx)?,
        Some(Interval::singleton(Decimal::ZERO)?)
    );
    let apart = Ball::new(-&tiny, Decimal::ZERO)?;
    assert!(!positive.overlaps(&apart));
    assert_eq!(positive.intersection_with(&apart, &mut cx)?, None);

    // Neither endpoint of this narrow ball fits exact arithmetic storage.
    let narrow = Ball::new(huge.clone(), tiny)?;
    let point = Ball::new(huge.clone(), Decimal::ZERO)?;
    assert!(positive.contains_ball(&narrow));
    assert!(narrow.contains_ball(&point));
    assert!(!point.contains_ball(&narrow));
    assert_eq!(
        point.intersection_with(&narrow, &mut cx)?,
        Some(Interval::singleton(huge)?)
    );
    let symmetric = Ball::new(Decimal::ZERO, point.center().clone())?;
    assert_eq!(
        symmetric.hull_with(&point, &mut cx)?,
        Interval::new(-point.center(), point.center().clone())?
    );
    assert!(cx.status().is_empty());
    assert_eq!(
        point.hull_with(&narrow, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
    Ok(())
}

#[test]
fn discard_overflowing_outer_endpoints() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let wide = Ball::new(Decimal::ZERO, Decimal::from(1000))?;
    let small = Ball::new(Decimal::ONE, Decimal::ONE)?;
    let inner = Interval::new(Decimal::ZERO, Decimal::from(2))?;
    assert_eq!(wide.intersection_with(&small, &mut cx)?, Some(inner));
    assert!(cx.status().is_empty());
    assert_eq!(wide.hull_with(&small, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn promoted_digits_after_cancellation() -> Test {
    let center = format!("1{}1", "0".repeat(250)).parse::<Decimal>()?;
    let big = Decimal::new(1, -251);
    for sign in [Decimal::ONE, -Decimal::ONE] {
        let a = Ball::new(&center * &sign, Decimal::ONE)?;
        let touch = Ball::new(&big * &sign, Decimal::ZERO)?;
        let outside = Ball::new(&big * &sign, Decimal::new(1, 300))?;
        assert!(a.contains_ball(&touch));
        assert!(!a.contains_ball(&outside));
        assert!(a.overlaps(&outside));
        let mut cx = Context::UNLIMITED;
        assert_eq!(
            a.intersection_with(&touch, &mut cx)?,
            Some(touch.interval_with(&mut cx)?)
        );
    }
    Ok(())
}
