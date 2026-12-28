//! Half-turn projections from exact coefficients and directed MPFR endpoints.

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
fn directed_endpoints_and_exact_axes() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_turns.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("coefficient")?;
        let scale = input.next().ok_or("scale")?.parse::<i32>()?;
        macro_rules! check {
            ($x:expr, $parts:expr) => {{
                let x = $x;
                let parts = $parts;
                for op in ["sinpi", "cospi", "tanpi"] {
                    for mode in MODES {
                        let want = input.next().ok_or("missing reference")?;
                        let value = match op {
                            "sinpi" => x.checked_sin_pi(mode),
                            "cospi" => x.checked_cos_pi(mode),
                            "tanpi" => x.checked_tan_pi(mode),
                            _ => return Err("unknown operation".into()),
                        };
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
                            Err(ConversionError::DivisionByZero) => String::from("pole"),
                            Err(e) => return Err(e.into()),
                        };
                        assert_eq!(got, want, "{kind} {m} {scale} {op} {mode:?}");
                        count += 1;
                    }
                }
            }};
        }
        macro_rules! fixed {
            ($t:ty) => {
                check!(m.parse::<$t>()?, |v: $t| (v.to_string(), 0))
            };
        }
        match kind {
            "fixed32" => fixed!(Fixed32<0>),
            "fixed64" => fixed!(Fixed64<0>),
            "fixed96" => fixed!(Fixed96<0>),
            "fixed128" => fixed!(Fixed128<0>),
            "fixed256" => fixed!(Fixed256<0>),
            "numeric" => fixed!(Numeric<76,0>),
            "scaled96" => check!(Scaled96::new(m.parse()?, scale)?, |v: Scaled96| (
                v.coefficient(),
                v.scale()
            )),
            "scaled128" => check!(Scaled128::new(m.parse()?, scale), |v: Scaled128| (
                v.coefficient(),
                v.scale()
            )),
            "scaled256" => check!(Scaled256::new(words(m)?, scale), |v: Scaled256| (
                integer(v.coefficient()),
                v.scale()
            )),
            "compact" => check!(Compact64::new(m.parse()?, scale)?, |v: Compact64| (
                v.coefficient(),
                v.scale()
            )),
            "dotnet" => {
                let a = m.parse::<i128>()?;
                check!(
                    DotNetDecimal::new(a < 0, a.unsigned_abs(), scale.try_into()?)?,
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
    assert_eq!(count, 10740);
    Ok(())
}

#[test]
fn axes_signed_zero_and_quarters() -> Test {
    for mode in MODES {
        let zero = DotNetDecimal::new(true, 0, 28)?;
        for v in [zero.checked_sin_pi(mode)?, zero.checked_tan_pi(mode)?] {
            assert_eq!(
                (v.is_sign_negative(), v.coefficient(), v.scale()),
                (true, 0, 28)
            );
        }
        for neg in [false, true] {
            let one = DotNetDecimal::new(neg, 100, 2)?;
            let sin = one.checked_sin_pi(mode)?;
            let tan = one.checked_tan_pi(mode)?;
            assert_eq!(
                (sin.is_sign_negative(), sin.coefficient(), sin.scale()),
                (neg, 0, 0)
            );
            assert_eq!(
                (tan.is_sign_negative(), tan.coefficient(), tan.scale()),
                (!neg, 0, 0)
            );
            let half = DotNetDecimal::new(neg, 150, 2)?;
            let cos = half.checked_cos_pi(mode)?;
            assert_eq!(
                (cos.is_sign_negative(), cos.coefficient(), cos.scale()),
                (false, 0, 0)
            );
            assert_eq!(
                half.checked_tan_pi(mode),
                Err(ConversionError::DivisionByZero)
            );
        }
        for (m, want) in [(25, 1), (75, -1), (-125, -1), (-175, 1)] {
            let y = Scaled128::new(m, 2).checked_tan_pi(mode)?;
            assert_eq!((y.coefficient(), y.scale()), (want, 0));
        }
    }
    Ok(())
}

#[test]
fn near_pole_survives_reduction() -> Test {
    let lo = Scaled256::new(words(&format!("4{}", "9".repeat(76)))?, 77);
    let hi = Scaled256::new(words(&format!("5{:076}", 1))?, 77);
    let limit = Scaled256::from_i128(3, -76);
    let negative = Scaled256::from_i128(-3, -76);
    for mode in MODES {
        assert!(lo.checked_tan_pi(mode)? > limit);
        assert!(hi.checked_tan_pi(mode)? < negative);
        assert!(lo.checked_cos_pi(mode)? > Scaled256::ZERO);
        assert!(hi.checked_cos_pi(mode)? < Scaled256::ZERO);
        type Fine = Fixed128<38>;
        let above = Fine::from_raw(5 * 10i128.pow(37) + 1);
        assert_eq!(above.checked_tan_pi(mode), Err(ConversionError::Range));
    }
    Ok(())
}

#[test]
fn extreme_scales_and_const_paths() -> Test {
    type Fine = Fixed32<{ i16::MAX }>;
    const SIN: Result<Fine, ConversionError> = Fine::from_raw(1).checked_sin_pi(Rounding::Up);
    const TAN: Result<Fine, ConversionError> = Fine::from_raw(1).checked_tan_pi(Rounding::Down);
    assert_eq!(SIN?.raw(), 4);
    assert_eq!(TAN?.raw(), 3);
    const UNIT: i128 = 10i128.pow(38);
    for mode in MODES {
        let tiny = Scaled128::new(1, i32::MAX);
        let farther = matches!(mode, Rounding::Up | Rounding::Ceiling);
        for value in [tiny.checked_sin_pi(mode)?, tiny.checked_tan_pi(mode)?] {
            assert_eq!(
                (value.coefficient(), value.scale()),
                (3 + i128::from(farther), i32::MAX)
            );
        }
        let cos = tiny.checked_cos_pi(mode)?;
        let inside = matches!(
            mode,
            Rounding::Down | Rounding::Floor | Rounding::ZeroFiveUp
        );
        assert_eq!(
            (cos.coefficient(), cos.scale()),
            (UNIT - i128::from(inside), 38)
        );
        let huge = Scaled128::new(i128::MIN, i32::MIN);
        assert_eq!(huge.checked_cos_pi(mode)?, Scaled128::new(1, 0));
        assert_eq!(huge.checked_sin_pi(mode)?, Scaled128::new(0, 0));
        assert_eq!(huge.checked_tan_pi(mode)?, Scaled128::new(0, 0));
    }
    Ok(())
}
