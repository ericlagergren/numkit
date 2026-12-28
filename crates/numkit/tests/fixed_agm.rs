//! Arithmetic-geometric means against directed MPFR and decimal projection.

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
fn directed_reference_values_and_scales() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_agm.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("first coefficient")?;
        let s = input.next().ok_or("first scale")?.parse::<i32>()?;
        let n = input.next().ok_or("second coefficient")?;
        let t = input.next().ok_or("second scale")?.parse::<i32>()?;
        macro_rules! check {
            ($x:expr, $y:expr, $parts:expr) => {{
                let (x, y) = ($x, $y);
                let parts = $parts;
                for mode in MODES {
                    let want = input.next().ok_or("missing reference")?;
                    for (a, b) in [(x, y), (y, x)] {
                        let value = a.checked_arithmetic_geometric_mean(b, mode)?;
                        let (coefficient, scale) = parts(value);
                        assert_eq!(
                            format!("{coefficient}:{scale}"),
                            want,
                            "{kind} {m} {s} {n} {t} {mode:?}"
                        );
                        count += 1;
                    }
                }
            }};
        }
        macro_rules! fixed {
            ($t:ty) => {
                check!(m.parse::<$t>()?, n.parse::<$t>()?, |v: $t| (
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
                Scaled96::new(m.parse()?, s)?,
                Scaled96::new(n.parse()?, t)?,
                |v: Scaled96| (v.coefficient(), v.scale())
            ),
            "scaled128" => check!(
                Scaled128::new(m.parse()?, s),
                Scaled128::new(n.parse()?, t),
                |v: Scaled128| (v.coefficient(), v.scale())
            ),
            "scaled256" => check!(
                Scaled256::new(words(m)?, s),
                Scaled256::new(words(n)?, t),
                |v: Scaled256| (integer(v.coefficient()), v.scale())
            ),
            "compact" => check!(
                Compact64::new(m.parse()?, s)?,
                Compact64::new(n.parse()?, t)?,
                |v: Compact64| (v.coefficient(), v.scale())
            ),
            "dotnet" => check!(
                DotNetDecimal::new(false, m.parse()?, s.try_into()?)?,
                DotNetDecimal::new(false, n.parse()?, t.try_into()?)?,
                |v: DotNetDecimal| (v.coefficient(), v.scale())
            ),
            _ => return Err("unexpected type".into()),
        }
        assert!(input.next().is_none());
    }
    assert_eq!(count, 5920);
    Ok(())
}

#[test]
fn const_domain_and_zero() -> Test {
    type Money = Fixed64<2>;
    const VALUE: Result<Money, ConversionError> = Money::from_raw(100)
        .checked_arithmetic_geometric_mean(Money::from_raw(200), Rounding::HalfEven);
    assert_eq!(VALUE?.raw(), 146);
    let zero = DotNetDecimal::new(true, 0, 17)?;
    let negative = DotNetDecimal::new(true, 1, 0)?;
    for mode in MODES {
        for (x, y) in [
            (zero, zero),
            (zero, DotNetDecimal::ONE),
            (DotNetDecimal::ONE, zero),
        ] {
            let z = x.checked_arithmetic_geometric_mean(y, mode)?;
            assert_eq!(
                (z.is_sign_negative(), z.coefficient(), z.scale()),
                (false, 0, 0)
            );
        }
        for (x, y) in [(zero, negative), (negative, zero), (negative, negative)] {
            assert_eq!(
                x.checked_arithmetic_geometric_mean(y, mode),
                Err(ConversionError::NonFinite)
            );
        }
        let a = Scaled128::new(i128::MIN, i32::MIN);
        assert_eq!(
            a.checked_arithmetic_geometric_mean(Scaled128::ZERO, mode),
            Err(ConversionError::NonFinite)
        );
    }
    Ok(())
}

#[test]
fn scale_invariance_with_odd_and_negative_product_exponents() -> Test {
    for mode in MODES {
        let value =
            Scaled96::new(1, 0)?.checked_arithmetic_geometric_mean(Scaled96::new(2, 1)?, mode)?;
        for shift in [-1_000_000_000, -1, 1, 1_000_000_000] {
            let x = Scaled96::new(1, shift)?;
            let y = Scaled96::new(2, shift + 1)?;
            let z = x.checked_arithmetic_geometric_mean(y, mode)?;
            assert_eq!(
                (z.coefficient(), z.scale()),
                (value.coefficient(), value.scale() + shift)
            );
        }
    }
    Ok(())
}

#[test]
fn unresolved_midpoint_does_not_guess() -> Test {
    // B = 2·10^76 and inputs B+1 ± 2·10^38. The lower evaluation
    // loses the entire positive correction in sqrt(B^2 + 1).
    type T = Fixed256<0>;
    let x = format!("1{}8{}1", "9".repeat(37), "0".repeat(37)).parse::<T>()?;
    let y = format!("2{}2{}1", "0".repeat(37), "0".repeat(37)).parse::<T>()?;
    let floor = format!("2{}", "0".repeat(76)).parse::<T>()?;
    let ceil = format!("2{}1", "0".repeat(75)).parse::<T>()?;
    for mode in MODES {
        let want = match mode {
            Rounding::Down | Rounding::Floor => Ok(floor),
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp => Ok(ceil),
            _ => Err(ConversionError::Inexact),
        };
        assert_eq!(x.checked_arithmetic_geometric_mean(y, mode), want);
    }
    Ok(())
}
