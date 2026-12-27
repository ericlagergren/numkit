//! Complex decimal arithmetic with explicit rounding, flags and exponent limits.
#![cfg(feature = "alloc")]

use numkit::{
    Complex, Context, ConversionError, Decimal, MAX_EXPONENT, MAX_PRECISION, Rational, Rounding,
    Status,
};

type Z = Complex<Decimal>;
type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn component_flags_are_independent() -> Result {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Down);
    cx.traps = Status::OVERFLOW | Status::UNDERFLOW;
    cx.raise(Status::DIVISION_BY_ZERO);
    let x = Z::new(Decimal::from(10000), Decimal::new(1, 5));
    let zero = Z::new(Decimal::ZERO, Decimal::ZERO);
    // Down saturates the real part at 999. It is still an overflow. The
    // imaginary part must also contribute its underflow and subnormal flags.
    assert_eq!(x.add_with(&zero, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(
        Status::DIVISION_BY_ZERO
            | Status::INEXACT
            | Status::ROUNDED
            | Status::OVERFLOW
            | Status::UNDERFLOW
            | Status::SUBNORMAL
    ));
    assert_eq!(cx.check(), Err(Status::OVERFLOW | Status::UNDERFLOW));
    let prior = cx.status();
    assert_eq!(x.sub_with(&x, &mut cx)?, zero);
    assert_eq!(cx.status(), prior);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.precision(), 3);
    assert_eq!(cx.exponents(), (-2, 2));
    Ok(())
}

#[test]
fn fused_cancellation() -> Result {
    let mut cx = Context::new(4)?.with_exponents(-2, 2)?;
    // The leading product 1005 is out of range, both components fit.
    let x = Z::new(Decimal::from(1005), Decimal::from(100));
    let y = Z::new(Decimal::ONE, Decimal::new(1, 1));
    let z = x.mul_with(&y, &mut cx)?;
    assert_eq!(z, Z::new(Decimal::from(995), Decimal::new(2005, 1)));
    assert_eq!(cx.status(), Status::EMPTY);
    let mut cx = Context::new(3)?;
    let x = Z::new(Decimal::new(10001, 2), Decimal::from(100));
    let y = Z::new(Decimal::from(100), Decimal::from(100));
    let z = x.mul_with(&y, &mut cx)?;
    assert_eq!(z, Z::new(Decimal::ONE, Decimal::from(20_000)));
    assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn magnitude_uses_directed_root() -> Result {
    let x = Z::new(Decimal::ONE, Decimal::ONE);
    let mut cx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    assert_eq!(x.abs_with(&mut cx)?, Decimal::new(142, 2));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    cx.rounding = Rounding::Floor;
    assert_eq!(x.abs_with(&mut cx)?, Decimal::new(141, 2));
    let x = Z::new(Decimal::new(75, 2), Decimal::ONE);
    // The exact magnitude is 1.25. Rounding the square first would give
    // 1.6 and turn the halfway case into a strict upward decision.
    let mut cx = Context::new(2)?;
    assert_eq!(x.norm_sqr_with(&mut cx)?, Decimal::new(16, 1));
    assert_eq!(x.abs_with(&mut cx)?, Decimal::new(12, 1));
    cx.rounding = Rounding::HalfUp;
    assert_eq!(x.abs_with(&mut cx)?, Decimal::new(13, 1));
    Ok(())
}

#[test]
fn squares_outside_exponent_limits() -> Result {
    for e in [5, -5, MAX_EXPONENT, -MAX_EXPONENT] {
        let make = |n| format!("{n}e{e}").parse::<Decimal>();
        let z = Z::new(make(3)?, make(4)?);
        let bound = e.abs();
        let mut cx = Context::new(7)?.with_exponents(-bound, bound)?;
        assert_eq!(z.abs_with(&mut cx)?, make(5)?);
        assert_eq!(
            z.div_with(&z, &mut cx)?,
            Z::new(Decimal::ONE, Decimal::ZERO)
        );
        let rotated = Z::new(-&z.im, z.re.clone());
        assert_eq!(
            rotated.div_with(&z, &mut cx)?,
            Z::new(Decimal::ZERO, Decimal::ONE)
        );
        assert_eq!(cx.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn signs_and_exact_context() -> Result {
    let zero = Z::new(-Decimal::ZERO, Decimal::ZERO);
    let one = Z::new(Decimal::ONE, Decimal::ZERO);
    let i = Z::new(Decimal::ZERO, Decimal::ONE);
    let mut cx = Context::UNLIMITED;
    let z = zero.div_with(&one, &mut cx)?;
    assert!(z.re.is_sign_negative() && !z.im.is_sign_negative());
    let z = one.div_with(&i, &mut cx)?;
    assert_eq!(z, Z::new(Decimal::ZERO, -Decimal::ONE));
    let z = i.div_with(&i, &mut cx)?;
    assert!(z.im.is_zero() && z.im.is_sign_negative());
    let x = Z::new(Decimal::ONE, Decimal::ONE);
    let z = one.div_with(&x, &mut cx)?;
    assert_eq!(z, Z::new(Decimal::new(5, 1), Decimal::new(-5, 1)));
    cx.rounding = Rounding::Floor;
    assert!(x.div_with(&x, &mut cx)?.im.is_sign_negative());
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(x.abs_with(&mut cx), Err(ConversionError::Invalid));
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let thirds = Z::new(Decimal::from(3), Decimal::from(3));
    assert_eq!(
        one.div_with(&thirds, &mut cx),
        Err(ConversionError::Invalid)
    );
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn rejected_inputs_and_work_limit() -> Result {
    let zero = Z::new(-Decimal::ZERO, Decimal::ZERO);
    let x = Z::new(Decimal::ONE, Decimal::ONE);
    let mut cx = Context::DEFAULT;
    cx.raise(Status::INEXACT);
    assert_eq!(
        x.div_with(&zero, &mut cx),
        Err(ConversionError::DivisionByZero)
    );
    for special in [Decimal::INFINITY, Decimal::NAN, Decimal::SNAN] {
        let invalid = Z::new(Decimal::ZERO, special);
        assert_eq!(
            x.add_with(&invalid, &mut cx),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            invalid.sub_with(&x, &mut cx),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            x.mul_with(&invalid, &mut cx),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            invalid.div_with(&zero, &mut cx),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(
            invalid.norm_sqr_with(&mut cx),
            Err(ConversionError::NonFinite)
        );
        assert_eq!(invalid.abs_with(&mut cx), Err(ConversionError::NonFinite));
    }
    assert_eq!(cx.clear_status(), Status::INEXACT);
    let far: Decimal = format!("1e{MAX_PRECISION}").parse()?;
    let axis = Z::new(far.clone(), Decimal::ZERO);
    assert_eq!(axis.abs_with(&mut cx)?, far);
    assert_eq!(cx.status(), Status::EMPTY);
    let split = Z::new(far, Decimal::ONE);
    assert_eq!(x.div_with(&split, &mut cx), Err(ConversionError::Range));
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(split.abs_with(&mut cx), Err(ConversionError::Range));
    assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn exact_rational_reference() -> Result {
    fn ratio(z: &Z) -> core::result::Result<Complex<Rational>, ConversionError> {
        Ok(Complex::new(z.re.to_rational()?, z.im.to_rational()?))
    }
    let mut state = 0x21b0_96ca_799e_01e3u64;
    let mut next = || {
        state = state.wrapping_mul(6364136223846793005).wrapping_add(1);
        Decimal::new(i128::from(state as i64), (state % 61) as i32 - 30)
    };
    for _ in 0..40 {
        let x = Z::new(next(), next());
        let y = Z::new(next(), next());
        let (a, b) = (ratio(&x)?, ratio(&y)?);
        let q = a.checked_div(&b)?;
        let product = &a * &b;
        let sum = &a + &b;
        let diff = &a - &b;
        let norm = a.norm_sqr();
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Up,
            Rounding::Down,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::ZeroFiveUp,
        ] {
            let mut cx = Context::new(7)?.with_rounding(mode);
            let mut reference = cx;
            for (got, want) in [
                (x.add_with(&y, &mut cx)?, &sum),
                (x.sub_with(&y, &mut cx)?, &diff),
                (x.mul_with(&y, &mut cx)?, &product),
                (x.div_with(&y, &mut cx)?, &q),
            ] {
                assert_eq!(got.re, want.re.to_decimal(&mut reference));
                assert_eq!(got.im, want.im.to_decimal(&mut reference));
            }
            assert_eq!(x.norm_sqr_with(&mut cx)?, norm.to_decimal(&mut reference));
        }
    }
    Ok(())
}
