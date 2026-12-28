//! Saturating decimal expressions and explicit division errors.

use core::num::Saturating as Integer;

use numkit::{
    ConversionError, DotNetDecimal as Net, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric,
    Rounding::{
        Ceiling, Down, Floor, HalfCeiling, HalfDown, HalfEven, HalfFloor, HalfUp, Up, ZeroFiveUp,
    },
    Saturating as Sat,
    fixed::Saturating as Decimal,
};

type Test = Result<(), ConversionError>;

#[test]
fn both_imports_and_constant_expressions() {
    type T = Fixed64<1>;
    const X: Sat<T> = Decimal(T::from_raw(15));
    const HALF: Decimal<T> = Sat(T::from_raw(5));
    const PRODUCT: Sat<T> = X.mul_round(HALF, HalfEven);
    const CANCEL: Sat<T> = X.mul_add(HALF, Sat(T::from_raw(-7)), HalfEven);
    const FAIL: Result<Sat<T>, ConversionError> = X.try_div(Sat(T::ZERO));
    assert_eq!(PRODUCT.0.raw(), 8);
    assert_eq!(X * HALF, PRODUCT);
    assert_eq!(CANCEL.0.raw(), 0);
    assert_eq!(FAIL, Err(ConversionError::DivisionByZero));
    assert_eq!(size_of::<Sat<T>>(), size_of::<T>());
    assert_eq!(
        (Integer(i64::MAX) + Integer(1)).0,
        (Sat(T::MAX) + X).0.raw()
    );
    assert_eq!(format!("{X:.2}"), "1.50");
    let mut z = Sat(T::MAX);
    z += &X;
    assert_eq!(z, Sat(T::MAX));
    z -= X;
    z *= &HALF;
    assert_eq!(z.0.raw(), (i64::MAX - 15) / 2);
    assert_eq!(core::ops::Sub::sub(&X, &HALF), Sat(T::from_raw(10)));
    assert_eq!(core::ops::Mul::mul(&HALF, X), PRODUCT);
    assert_eq!(core::ops::Add::add(HALF, &X), Sat(T::from_raw(20)));
}

#[test]
fn signed_limits_and_division() -> Test {
    macro_rules! limits {
        ($t:ty) => {{
            type D = $t;
            let (lo, hi, zero) = (Sat(D::MIN), Sat(D::MAX), Sat(D::ZERO));
            let one = Sat(D::parse_exact("1")?);
            let two = Sat(D::parse_exact("2")?);
            assert_eq!(hi + one, hi);
            assert_eq!(lo - one, lo);
            assert_eq!(lo - hi, lo);
            assert_eq!(hi - lo, hi);
            assert_eq!(-lo, hi);
            assert_eq!(lo.abs(), hi);
            assert_eq!(lo * two, lo);
            assert_eq!(lo * (-two), hi);
            assert_eq!(hi * two, hi);
            assert_eq!(lo.try_div(-one)?, hi);
            assert_eq!(hi.try_div(zero), Err(ConversionError::DivisionByZero));
            assert_eq!(zero.try_div(zero), Err(ConversionError::DivisionByZero));
            assert_eq!(hi.mul_add(two, -hi, HalfEven), hi);
            assert_eq!(hi * two - hi, zero);
        }};
    }
    limits!(Fixed32<0>);
    limits!(Fixed64<0>);
    limits!(Fixed96<0>);
    limits!(Fixed128<0>);
    limits!(Fixed256<0>);
    limits!(Numeric<3,0>);
    limits!(Numeric<76,0>);
    limits!(Net);
    Ok(())
}

#[test]
fn declared_scale_and_fusion() -> Test {
    type T = Numeric<3, 1>;
    let value = |n| T::from_i128(n).map(Sat);
    let (a, b, c) = (value(500)?, value(20)?, value(-10)?);
    assert_eq!(a * b + c, value(989)?);
    assert_eq!(a.mul_add(b, c, HalfEven), value(990)?);
    // A separate product rounds 0.05 to zero. The exact sum is 0.15.
    let (x, y) = (value(5)?, value(1)?);
    assert_eq!(x * y + y, y);
    assert_eq!(x.mul_add(y, y, HalfEven), value(2)?);
    let huge = Sat(Fixed32::<{ i16::MIN }>::from_raw(1));
    let tiny = Sat(Fixed32::<{ i16::MAX }>::from_raw(1));
    assert_eq!(huge * huge, Sat(Fixed32::MAX));
    assert_eq!((-huge) * huge, Sat(Fixed32::MIN));
    assert_eq!(tiny * tiny, Sat(Fixed32::ZERO));
    assert_eq!(tiny.mul_round(tiny, Ceiling), tiny);
    Ok(())
}

#[test]
fn halfway_and_errors_in_every_mode() {
    type T = Fixed32<1>;
    let half = Sat(T::from_raw(5));
    let unit = Sat(T::from_raw(1));
    let two = Sat(T::from_raw(20));
    let zero = Sat(T::ZERO);
    for mode in [
        Down,
        Floor,
        Ceiling,
        Up,
        HalfEven,
        HalfUp,
        HalfDown,
        HalfCeiling,
        HalfFloor,
        ZeroFiveUp,
    ] {
        for negative in [false, true] {
            let u = if negative { -unit } else { unit };
            let away = match mode {
                Up | HalfUp | ZeroFiveUp => true,
                Down | HalfEven | HalfDown => false,
                HalfCeiling | Ceiling => !negative,
                HalfFloor | Floor => negative,
            };
            let expected = if away { u } else { zero };
            assert_eq!(u.mul_round(half, mode), expected);
            assert_eq!(u.mul_add(half, zero, mode), expected);
            assert_eq!(u.try_div_round(two, mode), Ok(expected));
            assert_eq!(
                u.try_div_round(zero, mode),
                Err(ConversionError::DivisionByZero)
            );
        }
    }
}

#[test]
fn dotnet_scale_and_zero_sign() -> Test {
    let z = Sat(Net::new(true, 0, 15)?);
    assert!(z.0.is_sign_negative());
    assert_eq!((-z).0.to_bits(), Net::new(false, 0, 15)?.to_bits());
    assert_eq!(z.abs().0.to_bits(), (-z).0.to_bits());
    assert_eq!(
        Sat(Net::MAX).try_div(z),
        Err(ConversionError::DivisionByZero)
    );
    let edge = Sat(Net::new(false, Net::MAX_COEFFICIENT, 2)?);
    let product = edge * Sat(Net::TEN);
    assert_eq!(
        product.0.to_bits(),
        Net::new(false, Net::MAX_COEFFICIENT, 1)?.to_bits()
    );
    let a = Sat(Net::new(false, 120, 2)?);
    let q = a.try_div(Sat(Net::new(false, 3, 0)?))?;
    assert_eq!(q.0.to_bits(), Net::new(false, 40, 2)?.to_bits());
    let epsilon = Sat(Net::new(false, 1, 28)?);
    let half = Sat(Net::new(false, 5, 1)?);
    assert_eq!(epsilon * half, Sat(Net::ZERO));
    assert_eq!(epsilon.mul_round(half, HalfUp), epsilon);
    assert_eq!(Sat(Net::MAX).try_div(half)?, Sat(Net::MAX));
    assert_eq!(Sat(Net::MIN).try_div(half)?, Sat(Net::MIN));
    Ok(())
}
