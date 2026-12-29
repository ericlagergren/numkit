//! Log-sum-exp projections from exact coefficients and directed MPFR endpoints.

use numkit::{
    Compact64, ConversionError, DotNetDecimal, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256,
    Numeric, Rounding, Scaled96, Scaled128, Scaled256,
};

type Test = Result<(), Box<dyn std::error::Error>>;
const MODES: [Rounding; 10] = [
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
];

fn words(m: &str) -> Result<[u64; 4], ConversionError> {
    Ok(m.parse::<Fixed256<0>>()?.raw())
}

fn integer(m: [u64; 4]) -> String {
    Fixed256::<0>::from_raw(m).to_string()
}

#[test]
fn directed_endpoints_and_scales() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_logaddexp.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let my = input.next().ok_or("y")?;
        let sy = input.next().ok_or("ys")?.parse::<i32>()?;
        let mx = input.next().ok_or("x")?;
        let sx = input.next().ok_or("xs")?.parse::<i32>()?;
        macro_rules! check {
            ($y:expr, $x:expr, $parts:expr) => {{
                let y = $y;
                let x = $x;
                let parts = $parts;

                for mode in MODES {
                    let want = input.next().ok_or("missing reference")?;
                    for value in [y.checked_logaddexp(x, mode), x.checked_logaddexp(y, mode)] {
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
                            Err(e) => return Err(e.into()),
                        };
                        assert_eq!(got, want, "{kind} {my} {sy} {mx} {sx} {mode:?}");
                        count += 1;
                    }
                }
            }};
        }
        macro_rules! fixed {
            ($t:ty) => {
                check!(my.parse::<$t>()?, mx.parse::<$t>()?, |v: $t| (
                    v.to_string(),
                    0
                ))
            };
        }
        match kind {
            "fixed32" => fixed!(Fixed32<0>),
            "fixed64" => fixed!(Fixed64<0>),
            "fixed96" => fixed!(Fixed96<0>),
            "fixed128" => fixed!(Fixed128<0>),
            "fixed256" => fixed!(Fixed256<0>),
            "numeric" => fixed!(Numeric<76,0>),
            "scaled96" => check!(
                Scaled96::new(my.parse()?, sy)?,
                Scaled96::new(mx.parse()?, sx)?,
                |v: Scaled96| (v.coefficient(), v.scale())
            ),
            "scaled128" => check!(
                Scaled128::new(my.parse()?, sy),
                Scaled128::new(mx.parse()?, sx),
                |v: Scaled128| (v.coefficient(), v.scale())
            ),
            "scaled256" => check!(
                Scaled256::new(words(my)?, sy),
                Scaled256::new(words(mx)?, sx),
                |v: Scaled256| (integer(v.coefficient()), v.scale())
            ),
            "compact" => check!(
                Compact64::new(my.parse()?, sy)?,
                Compact64::new(mx.parse()?, sx)?,
                |v: Compact64| (v.coefficient(), v.scale())
            ),
            "dotnet" => {
                let y = my.parse::<i128>()?;
                let x = mx.parse::<i128>()?;
                check!(
                    DotNetDecimal::new(y < 0, y.unsigned_abs(), sy.try_into()?)?,
                    DotNetDecimal::new(x < 0, x.unsigned_abs(), sx.try_into()?)?,
                    |v: DotNetDecimal| {
                        let sign = if v.is_sign_negative() { "-" } else { "" };
                        (format!("{sign}{}", v.coefficient()), v.scale())
                    }
                );
            }
            _ => return Err("unknown format".into()),
        }
        assert!(input.next().is_none());
    }
    assert_eq!(count, 3260);
    Ok(())
}

#[test]
fn strict_increments_across_the_i32_range() -> Test {
    let large = Scaled128::new(1, i32::MIN);
    let tiny = Scaled128::new(1, i32::MAX);
    let unit = 10i128.pow(38);
    let fine = i32::MIN + 38;
    for (mode, increment) in [(Rounding::HalfEven, 0), (Rounding::Ceiling, 1)] {
        let v = large.checked_logaddexp(tiny, mode)?;
        assert_eq!((v.coefficient(), v.scale()), (unit + increment, fine));
        let negative = Scaled128::new(-1, i32::MIN);
        let v = negative.checked_logaddexp(negative, mode)?;
        assert_eq!((v.coefficient(), v.scale()), (-unit + increment, fine));
        let v = tiny.checked_logaddexp(negative, mode)?;
        assert_eq!((v.coefficient(), v.scale()), (1 + increment, i32::MAX));
    }
    // Straddle both short cuts. Just below the gap cutoff, the
    // correction's decimal exponent is beyond the u32 range in magnitude.
    for (mode, increment) in [(Rounding::Floor, 0), (Rounding::Ceiling, 1)] {
        for order in [77, 78] {
            let a = Scaled128::new(-1, -order);
            let v = a.checked_logaddexp(a, mode)?;
            assert_eq!(
                (v.coefficient(), v.scale()),
                (-unit + increment, 38 - order)
            );
        }
        for d in [9_999_999_999i128, 10_000_000_000] {
            let a = Scaled128::new(1, 0);
            let v = a.checked_logaddexp(Scaled128::new(1 - d, 0), mode)?;
            assert_eq!((v.coefficient(), v.scale()), (unit + increment, 38));
        }
    }
    assert_eq!(
        Scaled256::MAX.checked_logaddexp(Scaled256::MIN, Rounding::Ceiling),
        Err(ConversionError::Range)
    );
    assert_eq!(
        Scaled256::MAX.checked_logaddexp(Scaled256::MIN, Rounding::Floor)?,
        Scaled256::MAX
    );
    Ok(())
}

#[test]
fn scale_changes_and_signed_zero() -> Test {
    for negative in [false, true] {
        let z = DotNetDecimal::new(negative, 0, 17)?;
        for (mode, expected) in [(Rounding::Floor, 0), (Rounding::Ceiling, 1)] {
            let v = z.checked_logaddexp(DotNetDecimal::MIN, mode)?;
            assert_eq!(
                (v.is_sign_negative(), v.coefficient(), v.scale()),
                (false, expected, 28)
            );
        }
    }
    let x = Compact64::new((1 << 55) - 1, 0)?;
    let v = x.checked_logaddexp(x, Rounding::HalfEven)?;
    assert_eq!((v.coefficient(), v.scale()), (3_602_879_701_896_397, -1));
    assert_eq!(
        Compact64::MAX.checked_logaddexp(Compact64::MAX, Rounding::Ceiling),
        Err(ConversionError::Range)
    );
    assert_eq!(
        DotNetDecimal::MAX.checked_logaddexp(DotNetDecimal::MAX, Rounding::Floor)?,
        DotNetDecimal::MAX
    );
    Ok(())
}

#[test]
fn near_cancellation_and_unresolved() -> Test {
    // x = −floor(10^76 ln 2) × 10^-76. Resolving the last digit of
    // x + ln 2 for a full runtime coefficient needs more than 150 places.
    let m = words("-6931471805599453094172321214581765680755001343602552541206800094933936219696")?;
    let x = Scaled256::new(m, 76);
    for mode in MODES {
        assert_eq!(x.checked_logaddexp(x, mode), Err(ConversionError::Inexact));
    }
    // The same enclosure suffices when the quantum is fixed.
    let x = Fixed256::<76>::from_raw(m);
    assert_eq!(x.checked_logaddexp(x, Rounding::Floor)?.raw(), words("0")?);
    assert_eq!(
        x.checked_logaddexp(x, Rounding::Ceiling)?.raw(),
        words("1")?
    );
    Ok(())
}

#[test]
fn const_and_overflow() -> Test {
    type Cents = Fixed32<2>;
    const EXAMPLE: Result<Cents, ConversionError> =
        Cents::ZERO.checked_logaddexp(Cents::ZERO, Rounding::HalfEven);
    assert_eq!(EXAMPLE?.raw(), 69);
    assert_eq!(
        Cents::MAX.checked_logaddexp(Cents::MAX, Rounding::Floor),
        Err(ConversionError::Range)
    );
    Ok(())
}
