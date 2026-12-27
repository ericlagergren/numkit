//! Independent checks of the logarithmic derivative of gamma.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

fn decimal(s: &str) -> Decimal {
    s.parse().unwrap()
}

#[test]
fn directed_mpfr() {
    let mut count = 0;
    for row in include_str!("digamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let x = decimal(fields.next().unwrap());
        let reference = decimal(fields.next().unwrap());
        assert!(fields.next().is_none());
        for p in [7, 34, 100] {
            for mode in [
                Rounding::HalfEven,
                Rounding::HalfUp,
                Rounding::HalfDown,
                Rounding::HalfCeiling,
                Rounding::HalfFloor,
                Rounding::Down,
                Rounding::Up,
                Rounding::Floor,
                Rounding::Ceiling,
                Rounding::ZeroFiveUp,
            ] {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                let expected = cx.round(&reference);
                cx.clear_status();
                let result = cx.digamma(&x);
                assert_eq!(result, expected, "{x} {p} {mode:?}");
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
                count += 1;
            }
        }
    }
    assert_eq!(count, 720);
}

#[test]
fn poles_and_limits() {
    let mut cx = Context::new(8).unwrap();
    for x in [-Decimal::INFINITY, Decimal::from(-4), decimal("sNaN3")] {
        assert!(cx.digamma(&x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert_eq!(cx.digamma(&Decimal::ZERO), -Decimal::INFINITY);
    assert_eq!(cx.digamma(&-Decimal::ZERO), Decimal::INFINITY);
    assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(cx.digamma(&Decimal::INFINITY), Decimal::INFINITY);
    assert_eq!(cx.digamma(&decimal("NaN37")).to_string(), "NaN37");
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for mut exact_or_large in [Context::UNLIMITED, Context::new(4097).unwrap()] {
        assert!(exact_or_large.digamma(&Decimal::ONE).is_nan());
        assert_eq!(exact_or_large.status(), Status::INSUFFICIENT_STORAGE);
    }
}

#[test]
fn asymptotic_side_at_zero() {
    let mut cx = Context::new(4).unwrap().with_rounding(Rounding::Floor);
    assert_eq!(cx.digamma(&decimal("1e-20000")), decimal("-1.001e20000"));
    assert_eq!(cx.digamma(&decimal("-1e-20000")), decimal("9.999e19999"));
    cx.traps = Status::INEXACT;
    assert_eq!(
        cx.checked(|c| c.digamma(&Decimal::ONE)),
        Err(Status::INEXACT)
    );
}

#[test]
fn exact_reciprocal_near_negative_pole() {
    let mut exact = Context::UNLIMITED;
    let mut cx = Context::new(4).unwrap().with_rounding(Rounding::Ceiling);
    let h = decimal("1e-30000");
    let left = exact.sub(&-Decimal::ONE, &h);
    let right = exact.add(&-Decimal::ONE, &h);
    assert_eq!(cx.digamma(&left), decimal("1.001e30000"));
    assert_eq!(cx.digamma(&right), decimal("-9.999e29999"));
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
}

#[test]
fn reciprocal_at_the_exponent_limit() {
    let mut cx = Context::new(34).unwrap();
    let rounded = Status::ROUNDED | Status::INEXACT;
    for x in ["-1e-1000000000000000100", "-3e-1000000000000000100"] {
        assert_eq!(cx.digamma(&decimal(x)), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), rounded | Status::OVERFLOW);
    }

    // The negative Euler constant correction keeps the exact result
    // below the next decade even though the reciprocal alone overflows.
    let mut cx = Context::new(4).unwrap().with_rounding(Rounding::Floor);
    assert_eq!(
        cx.digamma(&decimal("-1e-1000000000000000000")),
        decimal("9.999e999999999999999999")
    );
    assert_eq!(cx.clear_status(), rounded);
}
