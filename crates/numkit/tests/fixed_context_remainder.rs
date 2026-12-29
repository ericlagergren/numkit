//! Exact fixed-point remainder with independent quotient and zero checks.
use numkit::{
    Compact64, ConversionError, DecimalFixed, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, InterchangeContext, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

type Test = Result<(), ConversionError>;

#[test]
fn truncation_and_conditions() -> Test {
    fn check<T: DecimalFixed + core::fmt::Debug + core::str::FromStr<Err = ConversionError>>()
    -> Test {
        let mut c = InterchangeContext::new(Rounding::Floor);
        let zero = "0.00".parse::<T>()?;
        let three = "3.00".parse::<T>()?;
        c.traps = Status::INVALID_OPERATION;
        for divisor in [three, "-3.00".parse()?] {
            for sign in ["", "-"] {
                // 11.25 / 3 = 3.75. Truncation leaves 2.25, even when
                // the selected mode would take the quotient to −4.
                let x = format!("{sign}11.25").parse()?;
                let r = c.fixed_rem(x, divisor)?;
                assert_eq!(r, format!("{sign}2.25").parse()?);
                assert_eq!(c.status(), Status::EMPTY);
            }
        }
        assert_eq!(
            c.fixed_rem(three, zero),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
        assert_eq!(
            c.fixed_rem(zero, zero),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(
            c.status(),
            Status::INVALID_OPERATION | Status::DIVISION_UNDEFINED
        );
        assert_eq!(
            c.checked(|w| w.fixed_rem(three, zero)),
            Err(Status::INVALID_OPERATION)
        );
        assert_eq!(c.checked(|w| w.fixed_rem(three, three)), Ok(Ok(zero)));
        Ok(())
    }
    check::<Fixed32<2>>()?;
    check::<Fixed64<2>>()?;
    check::<Fixed96<2>>()?;
    check::<Fixed128<2>>()?;
    check::<Fixed256<2>>()?;
    check::<Numeric<6, 2>>()?;
    check::<Compact64>()?;
    check::<Scaled96>()?;
    check::<Scaled128>()?;
    check::<Scaled256>()?;
    check::<DotNetDecimal>()
}

#[test]
fn exact_signed_zero_and_oversized_quotient() -> Test {
    let mut c = InterchangeContext::new(Rounding::Ceiling);
    let x = DotNetDecimal::new(true, 4, 0)?;
    let y = DotNetDecimal::new(true, 2000, 3)?;
    assert_eq!(
        c.fixed_rem(x, y)?.to_bits(),
        DotNetDecimal::new(true, 0, 3)?.to_bits()
    );
    assert_eq!(
        c.fixed_rem(Fixed32::<0>::MIN, Fixed32::from_raw(-1))?,
        Fixed32::ZERO
    );
    // The low 256 bits of the aligned divisor equal the dividend,
    // but the full magnitude of the divisor is larger.
    let x = Scaled128::new(111_640_776_459_647_778_038_511_153_295_128_526_848, 41);
    let y = Scaled128::new(123_897_535_483_928_329_103_220_953_959_296_061_403, 0);
    let r = c.fixed_rem(x, y)?;
    assert_eq!((r, r.scale()), (x, 41));
    // The gap 2^32 − 1 is 3 modulo 6. Since 10^6 ≡ 1 modulo 7,
    // the magnitude is 10^3 modulo 7, or 6 units of the finer quantum.
    for sign in [1, -1] {
        let x = Scaled256::from_i128(sign, i32::MIN);
        let y = Scaled256::from_i128(-7, i32::MAX);
        let r = c.fixed_rem(x, y)?;
        assert_eq!(
            (r, r.scale()),
            (Scaled256::from_i128(sign * 6, i32::MAX), i32::MAX)
        );
        assert_eq!(c.fixed_rem(y, x)?, y);
    }
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}
