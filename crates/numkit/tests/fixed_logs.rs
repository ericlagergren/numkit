//! Checked shifted logarithm projections from exact coefficients and directed MPFR endpoints.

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
fn directed_endpoints_and_integer_logarithms() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_logs.txt").lines() {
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
                            x.checked_log10p1(mode)
                        } else {
                            x.checked_log2p1(mode)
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
    assert_eq!(count, 5620);
    Ok(())
}

#[test]
fn poles_domain_and_zero_signs() -> Test {
    let mode = Rounding::HalfEven;
    for x in [Scaled128::new(-1, 0), Scaled128::new(-100, 2)] {
        assert_eq!(x.checked_log2p1(mode), Err(ConversionError::DivisionByZero));
        assert_eq!(
            x.checked_log10p1(mode),
            Err(ConversionError::DivisionByZero)
        );
    }
    for x in [Scaled128::new(-101, 2), Scaled128::MIN] {
        assert_eq!(x.checked_log2p1(mode), Err(ConversionError::NonFinite));
        assert_eq!(x.checked_log10p1(mode), Err(ConversionError::NonFinite));
    }
    let z = DotNetDecimal::new(true, 0, 28)?;
    let tiny = DotNetDecimal::new(true, 1, 28)?;
    for y in [
        z.checked_log2p1(mode)?,
        z.checked_log10p1(mode)?,
        tiny.checked_log10p1(mode)?,
    ] {
        assert!(y.is_sign_negative());
        assert_eq!(y.coefficient(), 0);
        assert_eq!(y.scale(), 28);
    }
    assert_eq!(
        Numeric::<3, 3>::MIN.checked_log10p1(mode),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn full_scale_tiny_inputs_and_remote_positive_correction() -> Test {
    let small = Scaled128::new(-1, i32::MAX);
    let large = Scaled128::new(1, i32::MIN);
    const BASE: i128 = (1i128 << 31) * 10i128.pow(28);
    for (mode, binary, decimal, delta) in [
        (Rounding::HalfEven, -1, 0, 0),
        (Rounding::Ceiling, -1, 0, 1),
        (Rounding::Floor, -2, -1, 0),
        (Rounding::ZeroFiveUp, -1, -1, 1),
    ] {
        for (v, m) in [
            (small.checked_log2p1(mode)?, binary),
            (small.checked_log10p1(mode)?, decimal),
        ] {
            assert_eq!((v.coefficient(), v.scale()), (m, i32::MAX));
        }
        let x = large.checked_log10p1(mode)?;
        assert_eq!((x.coefficient(), x.scale()), (BASE + delta, 28));
        let y = large.checked_log2p1(mode)?;
        assert!(y > Scaled128::new(7_130_000_000, 0));
        assert!(y < Scaled128::new(7_140_000_000, 0));
    }
    Ok(())
}

#[test]
fn const_paths_and_widest_alignment() -> Test {
    const MODE: Rounding = Rounding::HalfEven;
    const TEN: Result<Fixed64<0>, ConversionError> = Fixed64::from_raw(1023).checked_log2p1(MODE);
    const TINY: Result<Fixed32<{ i16::MAX }>, ConversionError> =
        Fixed32::from_raw(1).checked_log10p1(Rounding::Ceiling);
    assert_eq!(TEN?.raw(), 10);
    assert_eq!(TINY?.raw(), 1);
    // 1 + (2^255 - 1) requires a 256-bit magnitude.
    let x = Fixed256::<0>::MAX;
    assert_eq!(x.checked_log2p1(MODE)?, Fixed256::from_i128(255));
    Ok(())
}
