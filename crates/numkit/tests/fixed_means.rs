//! Pairwise means against independent rational and integer-root comparisons.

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
fn exact_reference_values_and_scales() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_means.txt").lines() {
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
                for geometric in [true, false] {
                    for mode in MODES {
                        let want = input.next().ok_or("missing reference")?;
                        for (a, b) in [(x, y), (y, x)] {
                            let value = if geometric {
                                a.checked_geometric_mean(b, mode)?
                            } else {
                                a.checked_harmonic_mean(b, mode)?
                            };
                            let (coefficient, scale) = parts(value);
                            assert_eq!(
                                format!("{coefficient}:{scale}"),
                                want,
                                "{kind} {m} {s} {n} {t} geometric={geometric} {mode:?}"
                            );
                            count += 1;
                        }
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
    assert_eq!(count, 10040);
    Ok(())
}

#[test]
fn extremes_and_const_paths() -> Test {
    type T = Fixed256<{ i16::MAX }>;
    type U = Numeric<76, { i16::MIN }>;
    const G: Result<T, ConversionError> = T::MAX.checked_geometric_mean(T::MAX, Rounding::Up);
    const H: Result<U, ConversionError> = U::MAX.checked_harmonic_mean(U::MAX, Rounding::Up);
    assert_eq!(G?, T::MAX);
    assert_eq!(H?, U::MAX);
    let x = DotNetDecimal::new(true, 0, 15)?;
    for value in [
        x.checked_geometric_mean(DotNetDecimal::ONE, Rounding::Floor)?,
        x.checked_harmonic_mean(x, Rounding::Floor)?,
    ] {
        assert_eq!(value, DotNetDecimal::ZERO);
        assert!(!value.is_sign_negative());
        assert_eq!(value.scale(), 0);
    }
    Ok(())
}

#[test]
fn negative_operands_even_with_zero() {
    macro_rules! check {
        ($($t:ty),+) => {$({
            let (x,y) = (<$t>::MIN, <$t>::ZERO);
            for (a,b) in [(x,y),(y,x),(x,x)] {
                assert_eq!(a.checked_geometric_mean(b,Rounding::Down), Err(ConversionError::NonFinite));
                assert_eq!(a.checked_harmonic_mean(b,Rounding::Up), Err(ConversionError::NonFinite));
            }
        })+};
    }
    check!(Fixed32<3>, Fixed64<-2>, Fixed96<0>, Fixed128<5>, Fixed256<-1>, Numeric<9,2>,
        Compact64, Scaled96, Scaled128, Scaled256, DotNetDecimal);
}
