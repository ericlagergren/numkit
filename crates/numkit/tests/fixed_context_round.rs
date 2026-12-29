//! Independent integer expectations for fixed-point rounding conditions.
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

fn rounded(n: i128, mode: Rounding) -> (i128, Status) {
    let q = n.abs() / 100;
    let r = n.abs() % 100;
    if r == 0 {
        return (
            n / 100,
            if n == 0 {
                Status::EMPTY
            } else {
                Status::ROUNDED
            },
        );
    }
    let up = match mode {
        Rounding::HalfEven => r > 50 || r == 50 && q % 2 != 0,
        Rounding::HalfUp => r >= 50,
        Rounding::HalfDown => r > 50,
        Rounding::HalfFloor => r > 50 || r == 50 && n < 0,
        Rounding::HalfCeiling => r > 50 || r == 50 && n > 0,
        Rounding::Down => false,
        Rounding::Up => true,
        Rounding::Ceiling => n > 0,
        Rounding::Floor => n < 0,
        Rounding::ZeroFiveUp => q % 5 == 0,
    };
    (
        n.signum() * (q + i128::from(up)),
        Status::ROUNDED | Status::INEXACT,
    )
}

#[test]
fn signed_hundredths_in_every_format() -> Test {
    fn check<T: DecimalFixed + core::fmt::Debug>(
        at: impl Fn(i128, i32) -> Result<T, ConversionError>,
        finest: i32,
    ) -> Test {
        for last in [0, 1, 2, 5, 9, 10] {
            for r in [0, 1, 49, 50, 51, 99] {
                for sign in [-1, 1] {
                    let n = sign * (last * 100 + r);
                    let x = at(n, 2)?;
                    let tiny = at(n, finest)?;
                    for mode in MODES {
                        let (m, status) = rounded(n, mode);
                        let mut c = InterchangeContext::new(mode);
                        let want = at(m, 0)?;
                        let q = c.fixed_quantize(x, 0)?;
                        assert_eq!(
                            (q, q.scale(), c.clear_status()),
                            (want, want.scale(), status)
                        );
                        let q = c.fixed_round_to_int(x)?;
                        assert_eq!(
                            (q, q.scale(), c.clear_status()),
                            (want, want.scale(), status)
                        );
                        let q = c.fixed_scaleb(tiny, -2)?;
                        assert_eq!(
                            (q, q.scale(), c.clear_status()),
                            (at(m, finest)?, finest, status)
                        );
                    }
                }
            }
        }
        Ok(())
    }
    macro_rules! cents {
        ($t:ty) => {
            check::<$t>(|m, s| format!("{m}e-{s}").parse(), 2)?;
        };
    }
    cents!(Fixed32<2>);
    cents!(Fixed64<2>);
    cents!(Fixed96<2>);
    cents!(Fixed128<2>);
    cents!(Fixed256<2>);
    cents!(Numeric<6,2>);
    check(Compact64::new, Compact64::MAX_SCALE)?;
    check(Scaled96::new, i32::MAX)?;
    check(|m, s| Ok(Scaled128::new(m, s)), i32::MAX)?;
    check(|m, s| Ok(Scaled256::from_i128(m, s)), i32::MAX)?;
    check(
        |m, s| DotNetDecimal::new(m < 0, m.unsigned_abs(), s as u8),
        28,
    )
}

#[test]
fn scale_and_coefficient_errors_are_distinct() -> Test {
    let mut c = InterchangeContext::new(Rounding::Ceiling);
    c.traps = Status::INVALID_OPERATION;
    let x = Compact64::new(1, 0)?;
    for scale in [
        i64::MIN,
        i64::from(Compact64::MIN_SCALE) - 1,
        i64::from(Compact64::MAX_SCALE) + 1,
        i64::MAX,
    ] {
        assert_eq!(c.fixed_quantize(x, scale), Err(ConversionError::Range));
        assert_eq!(
            c.checked(|w| w.fixed_quantize(Compact64::ZERO, scale)),
            Err(Status::INVALID_OPERATION)
        );
        assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    }
    let x = Scaled128::new(i128::MIN, 0);
    assert_eq!(c.fixed_quantize(x, i64::MAX), Err(ConversionError::Range));
    assert_eq!(c.clear_status(), Status::INVALID_OPERATION);
    c.traps = Status::OVERFLOW;
    assert_eq!(c.fixed_quantize(x, 1), Err(ConversionError::Range));
    assert_eq!(
        c.checked(|w| w.fixed_scaleb(x, 1)),
        Ok(Ok(Scaled128::new(i128::MIN, -1)))
    );
    let huge = Scaled128::new(i128::MIN, i32::MIN);
    assert_eq!(
        c.checked(|w| w.fixed_scaleb(huge, 1)),
        Err(Status::OVERFLOW)
    );
    assert_eq!(c.clear_status(), Status::OVERFLOW);
    let hi = Fixed32::<2>::MAX;
    assert_eq!(c.fixed_round_to_int(hi), Err(ConversionError::Range));
    assert_eq!(c.clear_status(), Status::OVERFLOW);
    assert_eq!(c.fixed_quantize(hi, i64::MAX)?, hi);
    assert_eq!(c.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn extreme_powers_and_quanta() -> Test {
    let mut c = InterchangeContext::new(Rounding::Down);
    let x = Scaled256::from_i128(125, 0);
    let z = c.fixed_scaleb(x, i32::MAX)?;
    assert_eq!((z.raw(), z.scale()), (x.raw(), -i32::MAX));
    assert_eq!(c.fixed_round_to_int(z)?.scale(), -i32::MAX);
    assert_eq!(c.status(), Status::EMPTY);
    let z = c.fixed_scaleb(x, i32::MIN)?;
    assert_eq!((z.raw(), z.scale()), ([12, 0, 0, 0], i32::MAX));
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let tiny = Fixed256::<2>::MIN;
    assert_eq!(c.fixed_quantize(tiny, i64::MIN)?, Fixed256::ZERO);
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    c.rounding = Rounding::Floor;
    assert_eq!(
        c.fixed_quantize(tiny, i64::MIN),
        Err(ConversionError::Range)
    );
    assert_eq!(c.clear_status(), Status::OVERFLOW);
    let coarse = Fixed64::<-3>::from_raw(200);
    assert_eq!(c.fixed_round_to_int(coarse)?, coarse);
    assert_eq!(c.status(), Status::EMPTY);
    assert_eq!(c.fixed_quantize(coarse, -5)?, coarse);
    assert_eq!(c.clear_status(), Status::ROUNDED);
    Ok(())
}

#[test]
fn dotnet_signed_zero_and_bounded_expansion() -> Test {
    let mut c = InterchangeContext::new(Rounding::Down);
    let net = |m, s| DotNetDecimal::new(true, m, s);
    let x = net(0, 28)?;
    assert_eq!(c.fixed_round_to_int(x)?.to_bits(), net(0, 0)?.to_bits());
    assert_eq!(c.fixed_scaleb(x, i32::MIN)?.to_bits(), x.to_bits());
    let one = net(1, 0)?;
    assert_eq!(
        c.fixed_quantize(one, i64::MAX)?.to_bits(),
        net(10u128.pow(28), 28)?.to_bits()
    );
    assert_eq!(c.status(), Status::EMPTY);
    assert_eq!(
        c.fixed_quantize(one, i64::MIN)?.to_bits(),
        net(0, 0)?.to_bits()
    );
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(c.fixed_scaleb(one, i32::MIN)?.to_bits(), x.to_bits());
    assert_eq!(c.clear_status(), Status::INEXACT | Status::ROUNDED);
    let hundred = net(100, 0)?;
    assert_eq!(c.fixed_quantize(hundred, -2)?.to_bits(), hundred.to_bits());
    assert_eq!(c.clear_status(), Status::ROUNDED);
    Ok(())
}
