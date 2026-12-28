//! Checked exponential projections from exact coefficients and directed MPFR endpoints.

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
fn directed_endpoints_and_integer_powers() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_exps.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("coefficient")?;
        let scale = input.next().ok_or("scale")?.parse::<i32>()?;
        macro_rules! check {
            ($x:expr, $parts:expr) => {{
                let x = $x;
                let parts = $parts;
                for decimal in [false, true] {
                    for mode in MODES {
                        let want = input.next().ok_or("missing reference")?;
                        let value = if decimal {
                            x.checked_exp10(mode)
                        } else {
                            x.checked_exp2(mode)
                        };
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
                            Err(e) => return Err(e.into()),
                        };
                        assert_eq!(got, want, "{kind} {m} {scale} decimal={decimal} {mode:?}");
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
    assert_eq!(count, 7300);
    Ok(())
}

#[test]
fn signed_zero_and_nearby_values() -> Test {
    let z = DotNetDecimal::new(true, 0, 28)?;
    for mode in MODES {
        for v in [z.checked_exp2(mode)?, z.checked_exp10(mode)?] {
            assert_eq!(v, DotNetDecimal::ONE);
            assert!(!v.is_sign_negative());
            assert_eq!(v.scale(), 0);
        }
    }
    const UNIT: i128 = 10i128.pow(38);
    for (input, mode, delta) in [
        (1, Rounding::Ceiling, 1),
        (1, Rounding::ZeroFiveUp, 1),
        (1, Rounding::Down, 0),
        (-1, Rounding::ZeroFiveUp, -1),
        (-1, Rounding::Floor, -1),
        (-1, Rounding::HalfEven, 0),
    ] {
        let x = Scaled128::new(input, i32::MAX);
        for v in [x.checked_exp2(mode)?, x.checked_exp10(mode)?] {
            assert_eq!(v.scale(), 38);
            assert_eq!(v.coefficient(), UNIT + delta);
        }
    }
    Ok(())
}

#[test]
fn coarse_scales_and_clamped_tiny_results() -> Test {
    type Coarse = Fixed64<{ i16::MIN }>;
    let least = Scaled256::from_i128(1, i32::MAX);
    for mode in MODES {
        let away = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        for x in [Coarse::from_raw(-1), Coarse::ZERO] {
            assert_eq!(x.checked_exp10(mode)?.raw(), i64::from(away));
            assert_eq!(x.checked_exp2(mode)?.raw(), i64::from(away));
        }
        let x = Scaled256::MIN;
        for tiny in [x.checked_exp2(mode)?, x.checked_exp10(mode)?] {
            assert_eq!(tiny.scale(), i32::MAX);
            assert_eq!(tiny, if away { least } else { Scaled256::ZERO });
        }
        assert_eq!(least.checked_exp2(mode)?.scale(), 76);
        assert_eq!(
            Scaled256::MAX.checked_exp10(mode),
            Err(ConversionError::Range)
        );
    }
    Ok(())
}

#[test]
fn exact_quantum_and_const_midpoint() -> Test {
    const HALF: Result<Fixed128<10>, ConversionError> =
        Fixed128::from_raw(-110_000_000_000).checked_exp2(Rounding::HalfEven);
    assert_eq!(HALF?.raw(), 4_882_812);
    let x = Fixed128::<10>::from_raw(-110_000_000_000);
    assert_eq!(x.checked_exp2(Rounding::HalfUp)?.raw(), 4_882_813);
    assert_eq!(x.checked_exp10(Rounding::Up)?.raw(), 1);
    let shifted = Scaled128::new(30, 1).checked_exp10(Rounding::HalfEven)?;
    assert_eq!((shifted.coefficient(), shifted.scale()), (1, -3));
    let p = Fixed256::<0>::from_i128(76);
    assert_eq!(
        p.checked_exp10(Rounding::Down)?.raw(),
        words(&format!("1{:076}", 0))?
    );
    assert_eq!(
        Fixed256::<0>::from_i128(77).checked_exp10(Rounding::Down),
        Err(ConversionError::Range)
    );
    Ok(())
}
