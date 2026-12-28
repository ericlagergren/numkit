//! Logarithm and inverse hyperbolic projections from exact coefficients and directed MPFR endpoints.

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

fn check(vectors: &str, operations: &[&str], expected: usize) -> Test {
    let mut count = 0;
    for line in vectors.lines() {
        let mut input = line.split_whitespace();
        let kind = input.next().ok_or("type")?;
        let m = input.next().ok_or("coefficient")?;
        let scale = input.next().ok_or("scale")?.parse::<i32>()?;
        macro_rules! check {
            ($x:expr, $parts:expr) => {{
                let x = $x;
                let parts = $parts;
                for &op in operations {
                    for mode in MODES {
                        let want = match input.next().ok_or("missing reference")? {
                            "zero" => "pole",
                            "negative" => "domain",
                            v => v,
                        };
                        let value = match op {
                            "asinh" => x.checked_asinh(mode),
                            "acosh" => x.checked_acosh(mode),
                            "atanh" => x.checked_atanh(mode),
                            "ln" => x.checked_ln(mode),
                            "log2" => x.checked_log2(mode),
                            "log10" => x.checked_log10(mode),
                            "ln_1p" => x.checked_ln_1p(mode),
                            "log2p1" => x.checked_log2p1(mode),
                            "log10p1" => x.checked_log10p1(mode),
                            _ => return Err("unknown operation".into()),
                        };
                        let got = match value {
                            Ok(v) => {
                                let (coefficient, s) = parts(v);
                                format!("{coefficient}:{s}")
                            }
                            Err(ConversionError::Range) => String::from("range"),
                            Err(ConversionError::DivisionByZero) => String::from("pole"),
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
    assert_eq!(count, expected);
    Ok(())
}

#[test]
fn directed_endpoints_and_integer_logarithms() -> Test {
    check(include_str!("fixed_logs.txt"), &["log2p1", "log10p1"], 5620)
}

#[test]
fn standard_and_natural_endpoints() -> Test {
    check(
        include_str!("fixed_standard_logs.txt"),
        &["ln", "log2", "log10", "ln_1p"],
        10080,
    )
}

#[test]
fn poles_domain_and_zero_signs() -> Test {
    let mode = Rounding::HalfEven;
    for x in [Scaled128::new(-1, 0), Scaled128::new(-100, 2)] {
        assert_eq!(x.checked_ln_1p(mode), Err(ConversionError::DivisionByZero));
        assert_eq!(x.checked_log2p1(mode), Err(ConversionError::DivisionByZero));
        assert_eq!(
            x.checked_log10p1(mode),
            Err(ConversionError::DivisionByZero)
        );
    }
    for x in [Scaled128::new(-101, 2), Scaled128::MIN] {
        assert_eq!(x.checked_ln_1p(mode), Err(ConversionError::NonFinite));
        assert_eq!(x.checked_log2p1(mode), Err(ConversionError::NonFinite));
        assert_eq!(x.checked_log10p1(mode), Err(ConversionError::NonFinite));
    }
    let z = DotNetDecimal::new(true, 0, 28)?;
    let tiny = DotNetDecimal::new(true, 1, 28)?;
    assert_eq!(z.checked_ln(mode), Err(ConversionError::DivisionByZero));
    assert_eq!(z.checked_log2(mode), Err(ConversionError::DivisionByZero));
    assert_eq!(z.checked_log10(mode), Err(ConversionError::DivisionByZero));
    for y in [
        z.checked_ln_1p(mode)?,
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

#[test]
fn exact_powers_across_the_scale_cutoff() -> Test {
    const LOG: Result<Scaled128, ConversionError> =
        Scaled128::new(1, i32::MIN).checked_log10(Rounding::Up);
    let v = LOG?;
    assert_eq!((v.coefficient(), v.scale()), (1i128 << 31, 0));
    for (k, m) in [
        (
            100,
            "7888609052210118054117285652827862296732064351090230047702789306640625",
        ),
        (
            109,
            "15407439555097886824447823540679418548304813185723105561919510364532470703125",
        ),
    ] {
        let x = Scaled256::new(words(m)?, k);
        for mode in MODES {
            let y = x.checked_log2(mode)?;
            assert_eq!(integer(y.coefficient()), (-k).to_string());
            assert_eq!(y.scale(), 0);
        }
    }
    Ok(())
}

#[test]
fn full_scale_and_tiny_natural_correction() -> Test {
    let big = Scaled128::new(1, i32::MIN);
    let tiny = Scaled128::new(1, i32::MAX);
    let negative = Scaled128::new(-1, i32::MAX);
    for mode in MODES {
        let v = tiny.checked_log10(mode)?;
        assert_eq!((v.coefficient(), v.scale()), (-i128::from(i32::MAX), 0));
        assert!(big.checked_ln(mode)? > Scaled128::new(4_940_000_000, 0));
        assert!(tiny.checked_ln(mode)? < Scaled128::new(-4_940_000_000, 0));
        assert!(big.checked_log2(mode)? > Scaled128::new(7_130_000_000, 0));
        assert!(tiny.checked_log2(mode)? < Scaled128::new(-7_130_000_000, 0));
        let p = if matches!(mode, Rounding::Down | Rounding::Floor) {
            0
        } else {
            1
        };
        let n = if matches!(mode, Rounding::Up | Rounding::Floor) {
            -2
        } else {
            -1
        };
        for (x, want) in [(tiny, p), (negative, n)] {
            let y = x.checked_ln_1p(mode)?;
            assert_eq!((y.coefficient(), y.scale()), (want, i32::MAX));
        }
    }
    Ok(())
}

#[test]
fn tiny_negative_limit_rounds_before_scale_selection() -> Test {
    type Fine = Fixed128<{ i16::MAX }>;
    let x = Scaled128::new(i128::MIN, i32::MAX);
    for mode in MODES {
        // The magnitude of ln(1+x) exceeds the coefficient limit
        // by less than half a unit. The final digit of 2^127 is 8.
        let directed = matches!(mode, Rounding::Floor | Rounding::Up);
        let expected = if directed {
            (i128::MIN / 10 - 1, i32::MAX - 1)
        } else {
            (i128::MIN, i32::MAX)
        };
        let y = x.checked_ln_1p(mode)?;
        assert_eq!((y.coefficient(), y.scale()), expected);
        let fixed = Fine::MIN.checked_ln_1p(mode);
        if directed {
            assert_eq!(fixed, Err(ConversionError::Range));
        } else {
            assert_eq!(fixed?, Fine::MIN);
        }
    }
    Ok(())
}

#[test]
fn inverse_hyperbolic_endpoints() -> Test {
    check(
        include_str!("fixed_inverse_hyperbolics.txt"),
        &["asinh", "acosh", "atanh"],
        9210,
    )
}

#[test]
fn exact_domain_boundaries() -> Test {
    let z = DotNetDecimal::new(true, 0, 28)?;
    let one = DotNetDecimal::new(false, 100, 2)?;
    let mode = Rounding::HalfEven;
    for v in [z.checked_asinh(mode)?, z.checked_atanh(mode)?] {
        assert_eq!(
            (v.is_sign_negative(), v.coefficient(), v.scale()),
            (true, 0, 28)
        );
    }
    let v = one.checked_acosh(mode)?;
    assert_eq!(
        (v.is_sign_negative(), v.coefficient(), v.scale()),
        (false, 0, 0)
    );
    assert_eq!(z.checked_acosh(mode), Err(ConversionError::NonFinite));

    let below = Scaled256::new(words(&"9".repeat(76))?, 76);
    let above = Scaled256::new(words(&format!("1{:076}", 1))?, 76);
    assert_eq!(below.checked_acosh(mode), Err(ConversionError::NonFinite));
    assert_eq!(above.checked_atanh(mode), Err(ConversionError::NonFinite));
    let acosh = above.checked_acosh(mode)?;
    assert!(acosh > Scaled256::from_i128(1, 38));
    assert!(acosh < Scaled256::from_i128(2, 38));
    let atanh = below.checked_atanh(mode)?;
    assert!(atanh > Scaled256::from_i128(87, 0));
    assert!(atanh < Scaled256::from_i128(88, 0));
    for sign in [-1, 1] {
        let pole = Scaled256::from_i128(100 * sign, 2);
        assert_eq!(
            pole.checked_atanh(mode),
            Err(ConversionError::DivisionByZero)
        );
    }
    Ok(())
}

#[test]
fn inverse_full_scale_and_cubic_corrections() -> Test {
    type Fine = Fixed128<{ i16::MAX }>;
    const ASINH: Result<Fine, ConversionError> = Fine::from_raw(1).checked_asinh(Rounding::Floor);
    const ATANH: Result<Fine, ConversionError> = Fine::from_raw(1).checked_atanh(Rounding::Ceiling);
    assert_eq!(ASINH?.raw(), 0);
    assert_eq!(ATANH?.raw(), 2);

    let big = Scaled128::new(1, i32::MIN);
    let tiny = Scaled128::new(1, i32::MAX);
    let min = Scaled128::new(i128::MIN, i32::MAX);
    for mode in MODES {
        for y in [big.checked_asinh(mode)?, big.checked_acosh(mode)?] {
            assert!(y > Scaled128::new(4_940_000_000, 0));
            assert!(y < Scaled128::new(4_950_000_000, 0));
        }
        assert_eq!(big.checked_atanh(mode), Err(ConversionError::NonFinite));
        let inward = matches!(mode, Rounding::Down | Rounding::Floor);
        let outward = matches!(mode, Rounding::Up | Rounding::Ceiling);
        let a = tiny.checked_asinh(mode)?;
        let t = tiny.checked_atanh(mode)?;
        assert_eq!(
            (a.coefficient(), a.scale()),
            (1 - i128::from(inward), i32::MAX)
        );
        assert_eq!(
            (t.coefficient(), t.scale()),
            (1 + i128::from(outward), i32::MAX)
        );

        let y = min.checked_atanh(mode)?;
        let expected = if matches!(mode, Rounding::Floor | Rounding::Up) {
            (i128::MIN / 10 - 1, i32::MAX - 1)
        } else {
            (i128::MIN, i32::MAX)
        };
        assert_eq!((y.coefficient(), y.scale()), expected);
    }
    Ok(())
}
