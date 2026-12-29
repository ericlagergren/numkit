//! Independent scale, sign, rounding and trap checks for fixed context products.

use numkit::{
    Compact64, ConversionError, DecimalFixed, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, InterchangeContext, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

type Test = Result<(), ConversionError>;

// At a half quantum with last retained digit 2, whether to increase the
// magnitude of a positive and a negative result respectively.
const TIES: [(Rounding, bool, bool); 10] = [
    (Rounding::HalfEven, false, false),
    (Rounding::HalfUp, true, true),
    (Rounding::HalfDown, false, false),
    (Rounding::HalfFloor, false, true),
    (Rounding::HalfCeiling, true, false),
    (Rounding::Down, false, false),
    (Rounding::Up, true, true),
    (Rounding::Ceiling, true, false),
    (Rounding::Floor, false, true),
    (Rounding::ZeroFiveUp, false, false),
];

fn zeros<T: DecimalFixed + core::fmt::Debug>(one: T, zero: T) {
    let mut c = InterchangeContext::default();
    c.traps = Status::INVALID_OPERATION | Status::DIVISION_BY_ZERO;
    assert_eq!(c.fixed_div(one, zero), Err(ConversionError::DivisionByZero));
    assert_eq!(c.check(), Err(Status::DIVISION_BY_ZERO));
    assert_eq!(c.clear_status(), Status::DIVISION_BY_ZERO);
    assert_eq!(
        c.fixed_div(zero, zero),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(c.check(), Err(Status::INVALID_OPERATION));
    assert_eq!(
        c.status(),
        Status::DIVISION_UNDEFINED | Status::INVALID_OPERATION
    );
}

#[test]
fn signed_ties_at_declared_scale() -> Test {
    fn check<T: DecimalFixed + core::fmt::Debug + core::str::FromStr<Err = ConversionError>>()
    -> Test {
        let one = "1.00".parse::<T>()?;
        zeros(one, "0.00".parse()?);
        for (mode, pos, neg) in TIES {
            let mut c = InterchangeContext::new(mode);
            for (sign, increment) in [("", pos), ("-", neg)] {
                // 1.25 × 0.50 = 0.625 and 1.00 / 8.00 = 0.125.
                let a = format!("{sign}1.25").parse()?;
                let b = format!("{sign}8.00").parse()?;
                let product = c.fixed_mul(a, "0.50".parse::<T>()?)?;
                let expected = if increment { "0.63" } else { "0.62" };
                assert_eq!(product, format!("{sign}{expected}").parse()?);
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                let quotient = c.fixed_div(one, b)?;
                let expected = if increment { "0.13" } else { "0.12" };
                assert_eq!(quotient, format!("{sign}{expected}").parse()?);
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
            }
            assert_eq!(c.fixed_mul(one, one)?, one);
            assert_eq!(c.clear_status(), Status::ROUNDED);
            assert_eq!(c.fixed_div(one, one)?, one);
            assert_eq!(c.status(), Status::EMPTY);
        }
        Ok(())
    }
    check::<Fixed32<2>>()?;
    check::<Fixed64<2>>()?;
    check::<Fixed96<2>>()?;
    check::<Fixed128<2>>()?;
    check::<Fixed256<2>>()?;
    check::<Numeric<6, 2>>()
}

#[test]
fn runtime_quantum_and_nonterminating_division() -> Test {
    macro_rules! check {
        ($ty:ty) => {{
            type T = $ty;
            let a = T::parse_quantum("-1.25")?;
            let b = T::parse_quantum("0.50")?;
            let one = T::parse_quantum("1.00")?;
            let eight = T::parse_quantum("-8.00")?;
            let three = T::parse_quantum("3")?;
            zeros(one, T::parse_quantum("0.00")?);
            for (mode, _, _) in TIES {
                let mut c = InterchangeContext::new(mode);
                let product = c.fixed_mul(a, b)?;
                assert_eq!(product, T::parse_quantum("-0.6250")?);
                assert_eq!(product.scale(), 4);
                let quotient = c.fixed_div(one, eight)?;
                assert_eq!(quotient, T::parse_quantum("-0.125")?);
                assert_eq!(quotient.scale(), 3);
                assert_eq!(c.status(), Status::EMPTY);
                let third = c.fixed_div(one, three)?;
                assert!(third > T::parse_quantum("0.33")?);
                assert!(third < T::parse_quantum("0.34")?);
                assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
            }
        }};
    }
    check!(Compact64);
    check!(Scaled96);
    check!(Scaled128);
    check!(Scaled256);
    check!(DotNetDecimal);
    Ok(())
}

#[test]
fn wide_products_and_extreme_shifts() -> Test {
    let mut c = InterchangeContext::default();
    type T = Fixed256<76>;
    let a = "4".parse::<T>()?;
    let b = "1.25".parse::<T>()?;
    let product = c.fixed_mul(a, b)?;
    assert_eq!(product, "5".parse()?);
    assert_eq!(c.clear_status(), Status::ROUNDED);
    assert_eq!(c.fixed_div(product, b)?, a);
    assert_eq!(c.clear_status(), Status::EMPTY);
    let hundred = Fixed32::<-2>::from_raw(1);
    assert_eq!(c.fixed_div(Fixed32::<-2>::from_raw(100), hundred)?, hundred);
    assert_eq!(c.clear_status(), Status::ROUNDED);
    let tiny = Scaled128::new(1, i32::MAX);
    let huge = Scaled128::new(1, i32::MIN);
    assert_eq!(c.fixed_mul(tiny, Scaled128::new(10, 1))?, tiny);
    assert_eq!(c.clear_status(), Status::ROUNDED);
    assert_eq!(
        c.fixed_mul(huge, Scaled128::new(1, -1))?,
        Scaled128::new(10, i32::MIN)
    );
    assert_eq!(c.clear_status(), Status::EMPTY);
    assert_eq!(c.fixed_div(tiny, huge)?, Scaled128::ZERO);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Up;
    assert_eq!(c.fixed_mul(tiny, tiny)?, tiny);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(c.fixed_div(huge, tiny), Err(ConversionError::Range));
    assert_eq!(c.clear_status(), Status::OVERFLOW);
    assert_eq!(c.fixed_mul(huge, huge), Err(ConversionError::Range));
    assert_eq!(c.clear_status(), Status::OVERFLOW);
    Ok(())
}

#[test]
fn signed_zero_and_scoped_traps() -> Test {
    let mut c = InterchangeContext::default();
    let zero = DotNetDecimal::new(true, 0, 4)?;
    let one = DotNetDecimal::new(false, 100, 2)?;
    let z = c.fixed_mul(zero, one)?;
    assert!(z.is_sign_negative() && z.coefficient() == 0);
    let z = c.fixed_div(zero, one)?;
    assert!(z.is_sign_negative() && z.coefficient() == 0);
    assert_eq!(c.status(), Status::EMPTY);
    zeros(one, zero);
    c.traps = Status::INEXACT;
    c.raise(Status::INEXACT);
    let third = Scaled128::new(3, 0);
    assert_eq!(
        c.checked(|w| w.fixed_div(Scaled128::new(1, 0), third)),
        Err(Status::INEXACT)
    );
    assert_eq!(
        c.checked(|w| w.fixed_mul(third, third)),
        Ok(Ok(Scaled128::new(9, 0)))
    );
    assert_eq!(c.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn runtime_ties_at_the_finest_scale() -> Test {
    // With x = ±125 units of the finest quantum, x/2 and x·0.5
    // both round ±62.5 units. The declared-scale tests use cents.
    fn check<T: DecimalFixed + core::fmt::Debug>(
        at_limit: impl Fn(i128) -> Result<T, ConversionError>,
        half: T,
        two: T,
    ) -> Test {
        for (mode, pos, neg) in TIES {
            let mut c = InterchangeContext::new(mode);
            for (sign, increment) in [(1, pos), (-1, neg)] {
                let x = at_limit(sign * 125)?;
                let y = at_limit(sign * (62 + i128::from(increment)))?;
                let product = c.fixed_mul(x, half)?;
                assert_eq!((product, product.scale()), (y, y.scale()));
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                let quotient = c.fixed_div(x, two)?;
                assert_eq!((quotient, quotient.scale()), (y, y.scale()));
                assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
            }
        }
        Ok(())
    }
    check(
        |m| Compact64::new(m, Compact64::MAX_SCALE),
        "0.5".parse()?,
        "2".parse()?,
    )?;
    check(|m| Scaled96::new(m, i32::MAX), "0.5".parse()?, "2".parse()?)?;
    check(
        |m| Ok(Scaled128::new(m, i32::MAX)),
        "0.5".parse()?,
        "2".parse()?,
    )?;
    check(
        |m| Ok(Scaled256::from_i128(m, i32::MAX)),
        "0.5".parse()?,
        "2".parse()?,
    )?;
    check(
        |m| DotNetDecimal::new(m < 0, m.unsigned_abs(), 28),
        "0.5".parse()?,
        "2".parse()?,
    )
}
