//! Fixed and runtime square root conditions with no allocator requirement.

use numkit::{
    ConversionError, DotNetDecimal, Fixed32, Fixed64, InterchangeContext, Numeric, Rounding,
    Scaled128, Status,
};

type Test = Result<(), ConversionError>;

#[test]
fn coarse_ties_and_preferred_scale() -> Test {
    // The positive square roots 50 and 150 are exact half-quantum ties
    // at scale -2. An exact result of 100 discards one trailing zero.
    type Hundreds = Fixed32<-2>;
    for (mode, first, next) in [
        (Rounding::HalfEven, 0, 2),
        (Rounding::HalfUp, 1, 2),
        (Rounding::HalfDown, 0, 1),
        (Rounding::HalfFloor, 0, 1),
        (Rounding::HalfCeiling, 1, 2),
        (Rounding::Down, 0, 1),
        (Rounding::Up, 1, 2),
        (Rounding::Ceiling, 1, 2),
        (Rounding::Floor, 0, 1),
        (Rounding::ZeroFiveUp, 1, 1),
    ] {
        let mut c = InterchangeContext::new(mode);
        for (input, expected) in [(25, first), (225, next)] {
            assert_eq!(c.fixed_sqrt(Hundreds::from_raw(input))?.raw(), expected);
            assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        assert_eq!(c.fixed_sqrt(Hundreds::from_raw(100))?.raw(), 1);
        assert_eq!(c.clear_status(), Status::ROUNDED);
        assert_eq!(c.fixed_sqrt(Hundreds::ZERO)?, Hundreds::ZERO);
        assert_eq!(c.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn exact_square_exceeds_scale_or_range() -> Test {
    let mut c = InterchangeContext::new(Rounding::HalfEven);
    // 1.42² = 2.0164. Rounding the square to cents would hide the loss.
    let x = Fixed64::<2>::from_raw(202);
    let y = c.fixed_sqrt(x)?;
    assert_eq!(y.raw(), 142);
    assert_eq!(y.checked_mul(y, c.rounding)?, x);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    // 46341² exceeds the signed 32-bit coefficient range.
    let y = c.fixed_sqrt(Fixed32::<0>::MAX)?;
    assert_eq!(y.raw(), 46341);
    assert_eq!(y.checked_mul(y, c.rounding), Err(ConversionError::Range));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let normal: Numeric<8, 4> = "2.2500".parse()?;
    assert_eq!(c.fixed_sqrt(normal)?.to_string(), "1.5000");
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn runtime_endpoints_and_signed_zero() -> Test {
    let mut c = InterchangeContext::new(Rounding::Floor);
    for (m, scale, expected_scale) in [(1, i32::MIN, i32::MIN / 2), (10, i32::MAX, 1 << 30)] {
        let y = c.fixed_sqrt(Scaled128::new(m, scale))?;
        assert_eq!((y.coefficient(), y.scale()), (m, expected_scale));
    }
    let z = c.fixed_sqrt(DotNetDecimal::new(true, 0, 27)?)?;
    assert_eq!(
        (z.is_sign_negative(), z.coefficient(), z.scale()),
        (true, 0, 14)
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    let y = c.fixed_sqrt(Scaled128::new(1, i32::MAX))?;
    assert!(y.scale() > 1 << 30);
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn checked_errors_and_repeated_traps() -> Test {
    let mut c = InterchangeContext::new(Rounding::Floor);
    c.traps = Status::INEXACT | Status::OVERFLOW | Status::INVALID_OPERATION;
    c.raise(Status::INEXACT);
    assert_eq!(
        c.checked(|w| w.fixed_sqrt(Fixed32::<0>::from_raw(2))),
        Err(Status::INEXACT)
    );
    assert_eq!(
        c.checked(|w| w.fixed_sqrt(Fixed32::<0>::from_raw(4))),
        Ok(Ok(Fixed32::<0>::from_raw(2)))
    );
    let (negative, flags) = c.scope(|w| w.fixed_sqrt(Scaled128::new(-1, i32::MIN)));
    assert_eq!(negative, Err(ConversionError::NonFinite));
    assert_eq!(flags, Status::INVALID_OPERATION);
    let (overflow, flags) = c.scope(|w| w.fixed_sqrt(Fixed32::<20>::from_raw(1)));
    assert_eq!(overflow, Err(ConversionError::Range));
    assert_eq!(flags, Status::OVERFLOW);
    assert_eq!(c.check(), Err(c.traps));
    assert_eq!(c.clear_status(), c.traps | Status::ROUNDED);
    assert_eq!(c.check(), Ok(()));
    Ok(())
}
