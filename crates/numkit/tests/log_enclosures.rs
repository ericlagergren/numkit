//! Directed bounds for natural logarithms of arbitrary-precision enclosures.
#![cfg(feature = "alloc")]

use numkit::{Ball, Context, ConversionError, Decimal, Interval, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn across_one_and_sticky_flags() -> Test {
    let mut cx = Context::new(6)?.with_rounding(Rounding::Down);
    cx.traps = Status::INEXACT;
    let old = Status::OVERFLOW | Status::INSUFFICIENT_STORAGE;
    cx.raise(old);
    let x = Interval::new(Decimal::new(5, 1), Decimal::from(2))?;
    assert_eq!(x.ln_with(&mut cx)?.to_string(), "[-0.693148, 0.693148]");
    assert_eq!(cx.status(), old | Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.checked(|c| x.ln_with(c)), Err(Status::INEXACT));
    assert_eq!(cx.traps, Status::INEXACT);
    assert_eq!(cx.rounding, Rounding::Down);
    Ok(())
}

#[test]
fn positive_domain_only() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    for lo in [Decimal::ZERO, -Decimal::ZERO, -Decimal::ONE] {
        let x = Interval::new(lo, Decimal::ONE)?;
        assert_eq!(x.ln_with(&mut cx), Err(ConversionError::Invalid));
    }
    for radius in [Decimal::ONE, Decimal::from(2)] {
        let x = Ball::new(Decimal::ONE, radius)?;
        assert_eq!(x.ln_with(&mut cx), Err(ConversionError::Invalid));
    }
    assert_eq!(cx.status(), Status::EMPTY);

    // The exact ball is positive, but its enclosure touches zero.
    let tiny = Ball::new(Decimal::new(1, 6), Decimal::ZERO)?;
    assert_eq!(tiny.ln_with(&mut cx), Err(ConversionError::Invalid));
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn overflow_and_tiny_results() -> Test {
    let mut narrow = Context::new(1)?.with_exponents(0, 0)?;
    for scale in [10, -10] {
        let x = Interval::singleton(Decimal::new(1, scale))?;
        assert_eq!(x.ln_with(&mut narrow), Err(ConversionError::Range));
        assert!(narrow.clear_status().contains(Status::OVERFLOW));
    }

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let x = Interval::singleton(Decimal::new(99_999_999, 8))?;
    let (lo, hi) = x.ln_with(&mut cx)?.into_bounds();
    assert_eq!(lo, Decimal::new(-1, 4));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.status().contains(Status::UNDERFLOW | Status::CLAMPED));
    Ok(())
}

#[test]
fn ball_spread_and_exact_context() -> Test {
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    cx.raise(Status::INSUFFICIENT_STORAGE);
    let input = Ball::new(Decimal::ONE, Decimal::new(5, 1))?;
    let output = input.ln_with(&mut cx)?;
    let expected = Interval::new(Decimal::new(-694, 3), Decimal::new(406, 3))?;
    assert!(output.interval_with(&mut cx)?.encloses(expected));
    let two = Ball::new(Decimal::from(2), Decimal::ZERO)?;
    assert_eq!(
        two.ln_with(&mut cx)?.into_parts(),
        (Decimal::new(694, 3), Decimal::new(1, 3))
    );

    let mut exact = Context::UNLIMITED;
    assert_eq!(two.ln_with(&mut exact), Err(ConversionError::Range));
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    let one = Ball::new(Decimal::ONE, Decimal::ZERO)?;
    assert_eq!(
        one.ln_with(&mut exact)?.into_parts(),
        (Decimal::ZERO, Decimal::ZERO)
    );
    Ok(())
}
