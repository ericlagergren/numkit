//! Checked roots against independent rational and directed MPFR comparisons.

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
fn directed_endpoints_and_exact_roots() -> Test {
    let mut count = 0;
    for line in include_str!("fixed_roots.txt").lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("coefficient")?;
        let scale = input.next().ok_or("scale")?.parse::<i32>()?;
        let degree = input.next().ok_or("degree")?.parse::<i64>()?;
        let n = u32::try_from(degree.unsigned_abs())?;
        macro_rules! check {
            ($x:expr, $parts:expr) => {{
                let x = $x;
                let parts = $parts;
                for mode in MODES {
                    let want = input.next().ok_or("missing reference")?;
                    let value = if degree > 0 {
                        x.checked_nth_root(n, mode)
                    } else {
                        x.checked_recip_nth_root(n, mode)
                    };
                    if degree == 2 {
                        assert_eq!(value, x.try_sqrt_round(mode));
                    }
                    let got = match value {
                        Ok(v) => {
                            let (coefficient, s) = parts(v);
                            format!("{coefficient}:{s}")
                        }
                        Err(ConversionError::Range) => String::from("range"),
                        Err(e) => return Err(e.into()),
                    };
                    assert_eq!(got, want, "{kind} {m} {scale} {degree} {mode:?}");
                    count += 1;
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
    assert_eq!(count, 4200);
    Ok(())
}

#[test]
fn domain_and_zero_quantum() -> Test {
    let mode = Rounding::Floor;
    let neg = Scaled128::new(-7, 8);
    assert_eq!(
        neg.checked_nth_root(4, mode),
        Err(ConversionError::NonFinite)
    );
    assert_eq!(
        neg.checked_recip_nth_root(4, mode),
        Err(ConversionError::NonFinite)
    );
    for s in [0, 1, 15, 28] {
        let z = DotNetDecimal::new(true, 0, s)?;
        for n in [1, 2, 3, 4, u32::MAX] {
            let root = z.checked_nth_root(n, mode)?;
            assert_eq!(root.coefficient(), 0);
            assert!(root.is_sign_negative());
            assert_eq!(u32::from(root.scale()), u32::from(s).div_ceil(n));
            assert_eq!(
                z.checked_recip_nth_root(n, mode),
                Err(ConversionError::DivisionByZero)
            );
        }
        assert_eq!(z.checked_nth_root(0, mode), Err(ConversionError::NonFinite));
        assert_eq!(
            z.checked_recip_nth_root(0, mode),
            Err(ConversionError::NonFinite)
        );
    }
    let z = Scaled256::from_i128(0, i32::MIN);
    let root = z.checked_nth_root(3, mode)?;
    assert_eq!(root, Scaled256::ZERO);
    assert_eq!(root.scale(), i32::MIN / 3);
    Ok(())
}

#[test]
fn const_paths_and_direct_reciprocal() -> Test {
    type Cents = Fixed64<2>;
    const MODE: Rounding = Rounding::HalfEven;
    const G: Result<Cents, ConversionError> = Cents::from_raw(1).checked_nth_root(3, MODE);
    const H: Result<Cents, ConversionError> = Cents::from_raw(1).checked_recip_nth_root(3, MODE);
    // The cube root of 0.01 rounds to 0.22. Its reciprocal rounds to
    // 4.64, while dividing by 0.22 would instead give 4.55.
    assert_eq!(G?.raw(), 22);
    assert_eq!(H?.raw(), 464);
    type Tiny = Fixed256<{ i16::MAX }>;
    type Large = Numeric<76, { i16::MIN }>;
    for n in [3, 9, u32::MAX] {
        assert_eq!(
            Tiny::MAX.checked_nth_root(n, MODE),
            Err(ConversionError::Range)
        );
        assert_eq!(
            Tiny::MIN.checked_recip_nth_root(n, MODE),
            Err(ConversionError::Range)
        );
        assert_eq!(Large::MAX.checked_nth_root(n, MODE)?, Large::ZERO);
        assert_eq!(
            Large::MAX.checked_recip_nth_root(n, Rounding::Up)?,
            Large::from_raw([1, 0, 0, 0])?
        );
    }
    Ok(())
}
