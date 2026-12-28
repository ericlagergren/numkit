//! Inverse angle projections from exact coefficients and directed MPFR endpoints.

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
    for line in include_str!("fixed_arcs.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("coefficient")?;
        let scale = input.next().ok_or("scale")?.parse::<i32>()?;
        macro_rules! check {
            ($x:expr, $parts:expr) => {{
                let x = $x;
                let parts = $parts;
                for op in ["asin", "acos", "atan", "asinpi", "acospi", "atanpi"] {
                    for mode in MODES {
                        let want = input.next().ok_or("missing reference")?;
                        let value = match op {
                            "asin" => x.checked_asin(mode),
                            "acos" => x.checked_acos(mode),
                            "atan" => x.checked_atan(mode),
                            "asinpi" => x.checked_asin_pi(mode),
                            "acospi" => x.checked_acos_pi(mode),
                            "atanpi" => x.checked_atan_pi(mode),
                            _ => return Err("unknown operation".into()),
                        };
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
                            Err(ConversionError::NonFinite) => String::from("domain"),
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
    assert_eq!(count, 15000);
    Ok(())
}

#[test]
fn exact_axes_prefer_short_scales() -> Test {
    for mode in MODES {
        let z = DotNetDecimal::new(true, 0, 28)?;
        for y in [
            z.checked_asin(mode)?,
            z.checked_asin_pi(mode)?,
            z.checked_atan(mode)?,
            z.checked_atan_pi(mode)?,
        ] {
            assert_eq!(
                (y.is_sign_negative(), y.coefficient(), y.scale()),
                (true, 0, 28)
            );
        }
        let u = DotNetDecimal::new(false, 100, 2)?;
        for y in [u.checked_acos(mode)?, u.checked_acos_pi(mode)?] {
            assert_eq!(
                (y.is_sign_negative(), y.coefficient(), y.scale()),
                (false, 0, 0)
            );
        }
        let y = z.checked_acos_pi(mode)?;
        assert_eq!(
            (y.is_sign_negative(), y.coefficient(), y.scale()),
            (false, 5, 1)
        );
        let quarter = Scaled128::new(-100, 2).checked_atan_pi(mode)?;
        assert_eq!((quarter.coefficient(), quarter.scale()), (-25, 2));
    }
    Ok(())
}

#[test]
fn remote_scales_resolve_open_rounding_cells() -> Test {
    const HALF: i128 = 5 * 10i128.pow(37);
    for mode in MODES {
        for sign in [-1, 1] {
            let tiny = Scaled128::new(sign, i32::MAX);
            let up = matches!(mode, Rounding::Up)
                || (mode == Rounding::Ceiling && sign > 0)
                || (mode == Rounding::Floor && sign < 0);
            let down = matches!(mode, Rounding::Down)
                || (mode == Rounding::Floor && sign > 0)
                || (mode == Rounding::Ceiling && sign < 0);
            let sticky = mode == Rounding::ZeroFiveUp;
            let asin = tiny.checked_asin(mode)?;
            assert_eq!(
                (asin.coefficient(), asin.scale()),
                (sign * (1 + i128::from(up)), i32::MAX)
            );
            let atan = tiny.checked_atan(mode)?;
            assert_eq!(
                (atan.coefficient(), atan.scale()),
                (sign * i128::from(!down), i32::MAX)
            );
            for y in [tiny.checked_asin_pi(mode)?, tiny.checked_atan_pi(mode)?] {
                assert_eq!(
                    (y.coefficient(), y.scale()),
                    (sign * i128::from(up || sticky), i32::MAX)
                );
            }
            let angle = tiny.checked_acos_pi(mode)?;
            let shift = if sign > 0 {
                -i128::from(down || sticky)
            } else {
                i128::from(matches!(mode, Rounding::Up | Rounding::Ceiling) || sticky)
            };
            assert_eq!((angle.coefficient(), angle.scale()), (HALF + shift, 38));
            let huge = Scaled128::new(sign, i32::MIN);
            let angle = huge.checked_atan_pi(mode)?;
            assert_eq!(
                (angle.coefficient(), angle.scale()),
                (sign * (HALF - i128::from(down || sticky)), 38)
            );
            assert_eq!(huge.checked_acos(mode), Err(ConversionError::NonFinite));
            assert_eq!(huge.checked_asin_pi(mode), Err(ConversionError::NonFinite));
        }
    }
    Ok(())
}

#[test]
fn const_fixed_and_range_paths() -> Test {
    type Fine = Fixed32<{ i16::MAX }>;
    const SIN: Result<Fine, ConversionError> = Fine::from_raw(1).checked_asin(Rounding::Up);
    const TAN: Result<Fine, ConversionError> = Fine::from_raw(1).checked_atan(Rounding::Down);
    assert_eq!(SIN?.raw(), 2);
    assert_eq!(TAN?.raw(), 0);
    for mode in MODES {
        assert_eq!(
            Fine::from_raw(1).checked_acos(mode),
            Err(ConversionError::Range)
        );
        assert_eq!(
            Fine::from_raw(0).checked_acos_pi(mode),
            Err(ConversionError::Range)
        );
        let min = Fixed128::<38>::from_raw(i128::MIN);
        assert_eq!(min.checked_asin(mode), Err(ConversionError::NonFinite));
        assert!(min.checked_atan(mode)?.raw() < 0);
        let neg_one = Fixed128::<38>::from_raw(-10i128.pow(38));
        assert_eq!(neg_one.checked_acos(mode), Err(ConversionError::Range));
    }
    Ok(())
}
