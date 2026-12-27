//! Outward exponentials for arbitrary-precision intervals and balls.
#![cfg(feature = "alloc")]

use numkit::{Ball, Context, ConversionError, Decimal, Interval, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_endpoints_and_fresh_conditions() -> Test {
    let mut cx = Context::new(6)?.with_rounding(Rounding::ZeroFiveUp);
    let old = Status::OVERFLOW | Status::INSUFFICIENT_STORAGE;
    cx.raise(old);
    cx.traps = Status::INEXACT;
    let input = Interval::new(-Decimal::ONE, Decimal::ONE)?;
    let result = input.exp_with(&mut cx)?;
    assert_eq!(result.to_string(), "[0.367879, 2.71829]");
    assert_eq!(cx.status(), old | Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.checked(|c| input.exp_with(c)), Err(Status::INEXACT));
    assert_eq!(cx.rounding, Rounding::ZeroFiveUp);
    assert_eq!(cx.traps, Status::INEXACT);
    Ok(())
}

#[test]
fn finite_extremes() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    // Just inside the range requiring repeated outward squaring.
    let large: Decimal = "9.99e18".parse()?;
    let tiny = Interval::singleton(-large.clone())?.exp_with(&mut cx)?;
    let (lo, hi) = tiny.into_bounds();
    assert!(lo.is_zero() && !lo.is_sign_negative());
    assert_eq!(hi, Decimal::new(1, 4));
    assert_eq!(
        cx.clear_status(),
        Status::UNDERFLOW | Status::SUBNORMAL | Status::CLAMPED | Status::ROUNDED | Status::INEXACT
    );

    // The lower endpoint saturates to a finite number. That overflow
    // must still fail, as must overflow at the upper endpoint alone.
    for lo in [large.clone(), Decimal::ZERO] {
        let input = Interval::new(lo, large.clone())?;
        assert_eq!(input.exp_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
    }
    Ok(())
}

#[test]
fn exact_and_exhausted() -> Test {
    let mut cx = Context::UNLIMITED;
    let zero = Ball::new(-Decimal::ZERO, Decimal::ZERO)?;
    let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    assert_eq!(zero.exp_with(&mut cx)?, one);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(one.exp_with(&mut cx), Err(ConversionError::Range));
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(zero.exp_with(&mut cx)?, one);
    Ok(())
}

#[test]
fn spread_and_midpoint_rounding() -> Test {
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    cx.raise(Status::OVERFLOW);
    let input = Ball::new(Decimal::ZERO, Decimal::ONE)?;
    let output = input.exp_with(&mut cx)?;
    let expected = Interval::new(Decimal::new(367, 3), Decimal::new(272, 2))?;
    assert!(output.interval_with(&mut cx)?.encloses(expected));
    let point = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    assert_eq!(
        point.exp_with(&mut cx)?.into_parts(),
        (Decimal::new(272, 2), Decimal::new(1, 2))
    );
    assert_eq!(cx.rounding, Rounding::Floor);
    Ok(())
}
