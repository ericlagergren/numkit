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
    compare(include_str!("fixed_exps.txt"), ["exp2", "exp10"], 7300)
}

#[test]
fn shifted_endpoint_and_integer_projections() -> Test {
    compare(include_str!("fixed_shift.txt"), ["exp2m1", "exp10m1"], 8400)
}

#[test]
fn natural_endpoints() -> Test {
    compare(
        include_str!("fixed_natural_exps.txt"),
        ["exp", "exp_m1"],
        10760,
    )
}

#[test]
fn hyperbolic_endpoints() -> Test {
    compare(
        include_str!("fixed_hyperbolics.txt"),
        ["sinh", "cosh", "tanh"],
        14820,
    )
}

fn compare<const N: usize>(data: &str, ops: [&str; N], expected: usize) -> Test {
    let mut count = 0;
    for line in data.lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("coefficient")?;
        let scale = input.next().ok_or("scale")?.parse::<i32>()?;
        macro_rules! check {
            ($x:expr, $parts:expr) => {{
                let x = $x;
                let parts = $parts;
                for op in ops {
                    for mode in MODES {
                        let want = input.next().ok_or("missing reference")?;
                        let value = match op {
                            "sinh" => x.checked_sinh(mode),
                            "cosh" => x.checked_cosh(mode),
                            "tanh" => x.checked_tanh(mode),
                            "exp" => x.checked_exp(mode),
                            "exp_m1" => x.checked_exp_m1(mode),
                            "exp2" => x.checked_exp2(mode),
                            "exp2m1" => x.checked_exp2m1(mode),
                            "exp10" => x.checked_exp10(mode),
                            "exp10m1" => x.checked_exp10m1(mode),
                            _ => return Err("unknown operation".into()),
                        };
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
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
    assert_eq!(count, expected);
    Ok(())
}

#[test]
fn signed_zero_and_nearby_values() -> Test {
    let z = DotNetDecimal::new(true, 0, 28)?;
    for mode in MODES {
        for v in [
            z.checked_exp(mode)?,
            z.checked_exp2(mode)?,
            z.checked_exp10(mode)?,
        ] {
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
        for v in [
            x.checked_exp(mode)?,
            x.checked_exp2(mode)?,
            x.checked_exp10(mode)?,
        ] {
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
            assert_eq!(x.checked_exp(mode)?.raw(), i64::from(away));
            assert_eq!(x.checked_exp10(mode)?.raw(), i64::from(away));
            assert_eq!(x.checked_exp2(mode)?.raw(), i64::from(away));
        }
        let x = Scaled256::MIN;
        for tiny in [
            x.checked_exp(mode)?,
            x.checked_exp2(mode)?,
            x.checked_exp10(mode)?,
        ] {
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

#[test]
fn shifted_signed_zero_and_tiny_increments() -> Test {
    let z = DotNetDecimal::new(true, 0, 28)?;
    let tiny = DotNetDecimal::new(true, 1, 28)?;
    for mode in MODES {
        for v in [
            z.checked_exp_m1(mode)?,
            z.checked_exp2m1(mode)?,
            z.checked_exp10m1(mode)?,
        ] {
            assert!(v.is_sign_negative());
            assert_eq!(v.coefficient(), 0);
            assert_eq!(v.scale(), 28);
        }
        for v in [tiny.checked_exp_m1(mode)?, tiny.checked_exp2m1(mode)?] {
            assert!(v.is_sign_negative());
            assert_eq!(v.scale(), 28);
            let zero = matches!(mode, Rounding::Ceiling | Rounding::Down);
            assert_eq!(v.coefficient(), u128::from(!zero));
        }
    }
    let x = Scaled128::new(-1, i32::MAX);
    for (mode, binary, decimal) in [
        (Rounding::Ceiling, 0, -2),
        (Rounding::Floor, -1, -3),
        (Rounding::HalfEven, -1, -2),
        (Rounding::ZeroFiveUp, -1, -2),
    ] {
        for (y, coefficient) in [
            (x.checked_exp2m1(mode)?, binary),
            (x.checked_exp10m1(mode)?, decimal),
        ] {
            assert_eq!((y.coefficient(), y.scale()), (coefficient, i32::MAX));
        }
    }
    Ok(())
}

#[test]
fn shifted_extremes_and_midpoints() -> Test {
    let x = Scaled128::MIN;
    const UNIT: i128 = 10i128.pow(38);
    for mode in MODES {
        let nearer_zero = matches!(
            mode,
            Rounding::Ceiling | Rounding::Down | Rounding::ZeroFiveUp
        );
        for v in [
            x.checked_exp_m1(mode)?,
            x.checked_exp2m1(mode)?,
            x.checked_exp10m1(mode)?,
        ] {
            assert_eq!(v.coefficient(), -UNIT + i128::from(nearer_zero));
            assert_eq!(v.scale(), 38);
        }
    }
    type T = Fixed64<1>;
    const HALF: Result<T, ConversionError> = T::from_raw(-20).checked_exp2m1(Rounding::HalfEven);
    assert_eq!(HALF?.raw(), -8);
    assert_eq!(
        T::from_raw(-20)
            .checked_exp2m1(Rounding::HalfCeiling)?
            .raw(),
        -7
    );
    type N = Numeric<4, 0>;
    let n = N::from_i128(4)?;
    assert_eq!(n.checked_exp10(Rounding::Down), Err(ConversionError::Range));
    assert_eq!(n.checked_exp10m1(Rounding::Up)?, N::MAX);
    Ok(())
}

#[test]
fn natural_correction_at_the_finest_scale() -> Test {
    type Fine = Fixed128<{ i16::MAX }>;
    const TINY: Result<Fine, ConversionError> = Fine::from_raw(1).checked_exp_m1(Rounding::Ceiling);
    assert_eq!(TINY?.raw(), 2);
    let positive = Scaled128::new(1, i32::MAX);
    let negative = Scaled128::new(-1, i32::MAX);
    let maximum = Scaled128::new(i128::MAX, i32::MAX);
    for mode in MODES {
        let outward = matches!(mode, Rounding::Up | Rounding::Ceiling);
        let inward = matches!(mode, Rounding::Down | Rounding::Ceiling);
        for (x, coefficient) in [
            (positive, 1 + i128::from(outward)),
            (negative, -1 + i128::from(inward)),
        ] {
            let v = x.checked_exp_m1(mode)?;
            assert_eq!((v.coefficient(), v.scale()), (coefficient, i32::MAX));
        }
        let v = maximum.checked_exp_m1(mode)?;
        let expected = if outward {
            (i128::MAX / 10 + 1, i32::MAX - 1)
        } else {
            (i128::MAX, i32::MAX)
        };
        assert_eq!((v.coefficient(), v.scale()), expected);
        let fixed = Fine::MAX.checked_exp_m1(mode);
        if outward {
            assert_eq!(fixed, Err(ConversionError::Range));
        } else {
            assert_eq!(fixed?, Fine::MAX);
        }
    }
    Ok(())
}

#[test]
fn hyperbolic_zero_and_tiny_corrections() -> Test {
    type F = Fixed128<{ i16::MAX }>;
    const TINY: Result<F, ConversionError> = F::from_raw(1).checked_sinh(Rounding::Up);
    assert_eq!(TINY?.raw(), 2);
    let z = DotNetDecimal::new(true, 0, 28)?;
    let x = Scaled128::new(1, i32::MAX);
    const UNIT: i128 = 10i128.pow(38);
    for mode in MODES {
        let away = matches!(mode, Rounding::Up | Rounding::Ceiling);
        let inward = matches!(mode, Rounding::Down | Rounding::Floor);
        for y in [z.checked_sinh(mode)?, z.checked_tanh(mode)?] {
            assert_eq!(
                (y.is_sign_negative(), y.coefficient(), y.scale()),
                (true, 0, 28)
            );
        }
        let cosh = z.checked_cosh(mode)?;
        assert_eq!(
            (cosh.is_sign_negative(), cosh.coefficient(), cosh.scale()),
            (false, 1, 0)
        );
        let tiny = DotNetDecimal::new(true, 1, 28)?.checked_tanh(mode)?;
        assert!(tiny.is_sign_negative());
        assert_eq!(tiny.scale(), 28);
        assert_eq!(
            tiny.coefficient(),
            u128::from(!matches!(mode, Rounding::Ceiling | Rounding::Down))
        );
        let sinh = x.checked_sinh(mode)?;
        let tanh = x.checked_tanh(mode)?;
        assert_eq!(
            (sinh.coefficient(), sinh.scale()),
            (1 + i128::from(away), i32::MAX)
        );
        assert_eq!(
            (tanh.coefficient(), tanh.scale()),
            (1 - i128::from(inward), i32::MAX)
        );
        let cosh = x.checked_cosh(mode)?;
        let next = away || matches!(mode, Rounding::ZeroFiveUp);
        assert_eq!(
            (cosh.coefficient(), cosh.scale()),
            (UNIT + i128::from(next), 38)
        );
        if away {
            assert_eq!(F::MAX.checked_sinh(mode), Err(ConversionError::Range));
        } else {
            assert_eq!(F::MAX.checked_sinh(mode)?, F::MAX);
        }
    }
    Ok(())
}

#[test]
fn tanh_approaches_unit_from_inside() -> Test {
    const UNIT: i128 = 10i128.pow(38);
    type Coarse = Fixed64<{ i16::MIN }>;
    for mode in MODES {
        for sign in [-1, 1] {
            let x = Scaled128::new(sign, i32::MIN);
            assert_eq!(x.checked_sinh(mode), Err(ConversionError::Range));
            assert_eq!(x.checked_cosh(mode), Err(ConversionError::Range));
            let inward = matches!(mode, Rounding::Down | Rounding::ZeroFiveUp)
                || (sign < 0 && mode == Rounding::Ceiling)
                || (sign > 0 && mode == Rounding::Floor);
            let v = x.checked_tanh(mode)?;
            assert_eq!(v.scale(), 38);
            assert_eq!(v.coefficient(), sign * (UNIT - i128::from(inward)));
        }
        let away = matches!(
            mode,
            Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
        );
        let y = Coarse::from_raw(1).checked_tanh(mode)?;
        assert_eq!(y.raw(), i64::from(away));
    }
    Ok(())
}
