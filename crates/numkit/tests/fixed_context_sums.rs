//! Signed fixed-point sums with runtime and declared scales.

use numkit::{
    Compact64, ConversionError, DecimalFixed, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128,
    Fixed256, InterchangeContext, Numeric, Rounding, Scaled96, Scaled128, Scaled256, Status,
};

type Test = Result<(), ConversionError>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfFloor,
    Rounding::HalfCeiling,
    Rounding::Down,
    Rounding::Up,
    Rounding::Ceiling,
    Rounding::Floor,
    Rounding::ZeroFiveUp,
];

#[test]
fn declared_scale_cancellation_and_overflow() {
    fn check<T: DecimalFixed + core::fmt::Debug>(min: T, max: T, zero: T) {
        for mode in MODES {
            let mut c = InterchangeContext::new(mode);
            assert_eq!(c.fixed_sub(min, min), Ok(zero));
            assert_eq!(c.fixed_add(min, zero), Ok(min));
            assert_eq!(c.status(), Status::EMPTY);
            assert_eq!(c.fixed_sub(max, min), Err(ConversionError::Range));
            assert_eq!(c.clear_status(), Status::OVERFLOW);
            assert_eq!(c.fixed_add(min, min), Err(ConversionError::Range));
            assert_eq!(c.clear_status(), Status::OVERFLOW);
        }
    }
    macro_rules! bounds {
        ($t:ty) => {
            check(<$t>::MIN, <$t>::MAX, <$t>::ZERO);
        };
    }
    bounds!(Fixed32<2>);
    bounds!(Fixed64<-3>);
    bounds!(Fixed96<2>);
    bounds!(Fixed128<2>);
    bounds!(Fixed256<76>);
    bounds!(Numeric<7, 3>);
}

#[test]
fn runtime_midpoints_and_carry() -> Test {
    // Evaluate ±(n + k/100) using both n + k/100 and (n+1) - (100-k)/100.
    // n fits the coefficient, 10n does not. The final digit is 2 or 9.
    // The second case carries across a power of ten.
    fn check<T: DecimalFixed + core::fmt::Debug>(
        places: usize,
        parse: impl Fn(&str) -> Result<T, ConversionError>,
    ) -> Test {
        let power = format!("1{}", "0".repeat(places));
        let prefix = format!("1{}", "0".repeat(places - 1));
        for (n, next, odd) in [
            (format!("{prefix}2"), format!("{prefix}3"), false),
            ("9".repeat(places), power, true),
        ] {
            for sign in ["", "-"] {
                let negative = sign == "-";
                let lo = parse(&format!("{sign}{n}"))?;
                let hi = parse(&format!("{sign}{next}"))?;
                for k in [49, 50, 51] {
                    let a = parse(&format!("{sign}0.{k}"))?;
                    let b = parse(&format!("{sign}0.{}", 100 - k))?;
                    for mode in MODES {
                        let up = match mode {
                            Rounding::HalfEven => k > 50 || k == 50 && odd,
                            Rounding::HalfUp => k >= 50,
                            Rounding::HalfDown => k > 50,
                            Rounding::HalfCeiling => k > 50 || k == 50 && !negative,
                            Rounding::HalfFloor => k > 50 || k == 50 && negative,
                            Rounding::Down | Rounding::ZeroFiveUp => false,
                            Rounding::Up => true,
                            Rounding::Ceiling => !negative,
                            Rounding::Floor => negative,
                        };
                        let want = if up { hi } else { lo };
                        let mut c = InterchangeContext::new(mode);
                        let z = c.fixed_add(lo, a)?;
                        assert_eq!((z, z.scale()), (want, 0));
                        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                        let z = c.fixed_sub(hi, b)?;
                        assert_eq!((z, z.scale()), (want, 0));
                        assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
                    }
                }
            }
        }
        Ok(())
    }
    check(16, Compact64::parse_quantum)?;
    check(28, DotNetDecimal::parse_quantum)?;
    check(28, Scaled96::parse_quantum)?;
    check(38, Scaled128::parse_quantum)?;
    check(76, Scaled256::parse_quantum)
}

#[test]
fn borrow_and_sticky_across_extreme_scales() -> Test {
    let huge = Scaled128::new(1, i32::MIN);
    let tiny = Scaled128::new(1, i32::MAX);
    let fine_zero = Scaled128::new(0, i32::MAX);
    let p = 10_i128.pow(38);
    let at = |m| Scaled128::new(m, i32::MIN + 38);
    for mode in MODES {
        let mut c = InterchangeContext::new(mode);
        let z = c.fixed_add(huge, fine_zero)?;
        assert_eq!((z.coefficient(), z.scale()), (p, i32::MIN + 38));
        assert_eq!(c.clear_status(), Status::ROUNDED);
        let plus = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        let below = matches!(
            mode,
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
        );
        let above = matches!(
            mode,
            Rounding::Down | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        assert_eq!(c.fixed_add(tiny, huge)?, at(p + i128::from(plus)));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(c.fixed_sub(huge, tiny)?, at(p - i128::from(below)));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(c.fixed_sub(tiny, huge)?, at(-p + i128::from(above)));
        assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}

#[test]
fn exact_cancellation_and_signed_zeros() -> Test {
    let wide = Scaled256::parse_quantum(&format!("1{}", "0".repeat(76)))?;
    let less = Scaled256::parse_quantum(&"9".repeat(76))?;
    let mut c = InterchangeContext::new(Rounding::Floor);
    assert_eq!(c.fixed_sub(wide, less)?, Scaled256::from_i128(1, 0));
    let one = Scaled128::new(1, 0);
    let minus = Scaled128::new(-100, 2);
    let z = c.fixed_add(one, minus)?;
    assert_eq!((z.coefficient(), z.scale()), (0, 2));
    let x = DotNetDecimal::new(true, 0, 28)?;
    let y = DotNetDecimal::new(true, 0, 0)?;
    for z in [c.fixed_add(x, y)?, c.fixed_sub(x, y)?, c.fixed_sub(y, x)?] {
        assert_eq!(z.to_bits(), DotNetDecimal::new(false, 0, 28)?.to_bits());
    }
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn coarsest_scale_limits_and_traps() -> Test {
    let mut c = InterchangeContext::new(Rounding::Down);
    let x = Compact64::MAX;
    let tiny = Compact64::new(1, Compact64::MAX_SCALE)?;
    let y = DotNetDecimal::new(false, DotNetDecimal::MAX_COEFFICIENT, 0)?;
    let tick = DotNetDecimal::new(false, 1, 28)?;
    assert_eq!(c.fixed_add(x, tiny)?, x);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    assert_eq!(c.fixed_add(y, tick)?, y);
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    c.traps = Status::OVERFLOW;
    c.rounding = Rounding::Ceiling;
    assert_eq!(c.fixed_add(x, tiny), Err(ConversionError::Range));
    assert_eq!(c.check(), Err(Status::OVERFLOW));
    assert_eq!(c.checked(|w| w.fixed_add(y, tick)), Err(Status::OVERFLOW));
    assert_eq!(c.checked(|w| w.fixed_sub(x, x)), Ok(Ok(Compact64::ZERO)));
    assert_eq!(c.status(), Status::OVERFLOW);
    Ok(())
}

#[test]
fn coarsen_once_after_a_coefficient_carry() -> Test {
    let mut c = InterchangeContext::new(Rounding::HalfEven);
    let x = Scaled128::new(10_i128.pow(38), 0);
    let z = c.fixed_add(x, x)?;
    assert_eq!((z.coefficient(), z.scale()), (2 * 10_i128.pow(37), -1));
    assert_eq!(c.clear_status(), Status::ROUNDED);
    let a = Compact64::new((1_i128 << 55) - 1, 1)?;
    // The nearest tenth would exceed the signed coefficient limit.
    let z = c.fixed_add(a, Compact64::new(6, 2)?)?;
    assert_eq!((z.coefficient(), z.scale()), (3_602_879_701_896_397, 0));
    assert_eq!(c.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}
