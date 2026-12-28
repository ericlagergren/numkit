//! Bounded decimal input and one-step rounding to three output styles.
use numkit::{
    ConversionError::{self, Invalid, Range},
    Fixed256, Rational32, Rational64, Rational128, Rational256, Rounding,
};

#[test]
fn grammar_and_limits() -> Result<(), ConversionError> {
    for (text, n, d) in [
        ("-0.1(6)", -1, 6),
        ("+1.25e-3", 1, 800),
        ("0.(9)", 1, 1),
        ("-.0(0)", 0, 1),
        ("0.1(6)E+2", 50, 3),
        ("1.(6)e-1", 1, 6),
        (".(003)", 1, 333),
    ] {
        let x = Rational32::new(n, d)?;
        assert_eq!(Rational32::parse_decimal(text)?, x);
        assert_eq!(Rational64::parse_decimal(text)?, Rational64::from(x));
        assert_eq!(Rational128::parse_decimal(text)?, Rational128::from(x));
        assert_eq!(Rational256::parse_decimal(text)?, Rational256::from(x));
        assert!(text.parse::<Rational32>().is_err());
    }
    for s in [
        "", "1(3)", "1.()", "1.(2)3", "1.(3)(4)", ".", "1e-", "2e5e3", "0.1(2a)", "2/3", "1.٢",
    ] {
        assert_eq!(Rational256::parse_decimal(s), Err(Invalid), "{s}");
    }
    assert_eq!(
        Rational32::parse_decimal_with_limit("1.2(3)e-03", 6)?,
        Rational32::new(37, 30000)?
    );
    for s in ["1.2(3)e-03", "1.2(3)e001", "1e-2147483648", "1e2147483648"] {
        assert_eq!(
            Rational64::parse_decimal_with_limit(s, 5),
            Err(Range),
            "{s}"
        );
    }
    let long = format!("0.({})", "3".repeat(153));
    assert_eq!(Rational32::parse_decimal(&long)?, Rational32::new(1, 3)?);
    assert_eq!(Rational32::parse_decimal_with_limit(&long, 153), Err(Range));
    let longer = format!("0.({})", "3".repeat(154));
    #[cfg(feature = "alloc")]
    assert_eq!(
        Rational256::parse_decimal_with_limit(&longer, usize::MAX)?,
        "1/3".parse::<Rational256>()?
    );
    #[cfg(not(feature = "alloc"))]
    assert_eq!(
        Rational256::parse_decimal_with_limit(&longer, usize::MAX),
        Err(Range)
    );
    assert_eq!(Rational256::parse_decimal("0e153")?, Rational256::ZERO);
    assert_eq!(Rational256::parse_decimal("0e154"), Err(Range));
    Ok(())
}

#[test]
fn reduce_before_narrowing() -> Result<(), ConversionError> {
    assert_eq!(
        Rational32::parse_decimal("-2147483648000e-3")?,
        Rational32::from_integer(i32::MIN)
    );
    assert_eq!(Rational32::parse_decimal("2147483648"), Err(Range));
    assert_eq!(Rational32::parse_decimal("1e-10"), Err(Range));
    assert_eq!(
        Rational32::parse_decimal("5e-10")?,
        Rational32::new(1, 2_000_000_000)?
    );
    assert_eq!(
        Rational32::parse_decimal("25e-11")?,
        Rational32::new(1, 4_000_000_000)?
    );
    assert_eq!(Rational256::parse_decimal("1e-78"), Err(Range));
    let x = Rational256::from_integer(Fixed256::MIN);
    let text = format!("{x}.{}", "0".repeat(77));
    assert_eq!(Rational256::parse_decimal(&text)?, x);
    Ok(())
}

#[test]
fn adapters() -> Result<(), ConversionError> {
    use Rounding::{Down, Floor, HalfEven, HalfUp, ZeroFiveUp};
    let x = Rational32::parse_decimal("1.245")?;
    assert_eq!(x.fixed(2, HalfEven)?.to_string(), "1.24");
    assert_eq!(x.fixed(2, HalfUp)?.to_string(), "1.25");
    assert_eq!(x.scientific(2, HalfEven)?.to_string(), "1.24E+0");
    assert_eq!(x.percent(0, HalfEven)?.to_string(), "124%");
    assert_eq!(format!("{:+09.1}", x.percent(2, HalfEven)?), "+0124.50%");
    let tie = Rational32::parse_decimal("-1.245")?;
    assert_eq!(tie.fixed(2, Rounding::HalfCeiling)?.to_string(), "-1.24");
    assert_eq!(tie.fixed(2, Rounding::HalfFloor)?.to_string(), "-1.25");
    let y = Rational64::parse_decimal("-0.00001")?;
    assert_eq!(y.fixed(2, Down)?.to_string(), "-0.00");
    assert_eq!(y.percent(2, HalfEven)?.to_string(), "-0.00%");
    assert_eq!(y.percent(2, Floor)?.to_string(), "-0.01%");
    assert_eq!(y.scientific(2, HalfEven)?.to_string(), "-1.00E-5");
    assert_eq!(Rational32::ZERO.scientific(0, Down)?.to_string(), "0E+0");
    let z = Rational128::parse_decimal("999.5")?;
    assert_eq!(z.scientific(2, HalfEven)?.to_string(), "1.00E+3");
    assert_eq!(z.scientific(1, Down)?.to_string(), "9.9E+2");
    assert_eq!(
        Rational32::parse_decimal("0.009995")?
            .scientific(2, HalfEven)?
            .to_string(),
        "1.00E-2"
    );
    assert_eq!(
        Rational32::parse_decimal("0.0501")?
            .percent(0, ZeroFiveUp)?
            .to_string(),
        "6%"
    );
    let above = Rational256::parse_decimal("1.2450000000000000000000000000000000000000001")?;
    assert_eq!(above.fixed(2, HalfEven)?.to_string(), "1.25");
    assert_eq!(above.scientific(2, HalfEven)?.to_string(), "1.25E+0");
    assert_eq!(above.percent(0, HalfEven)?.to_string(), "125%");
    assert!(matches!(above.fixed(usize::MAX, Down), Err(Range)));
    assert!(matches!(above.percent(152, Down), Err(Range)));
    assert!(matches!(above.scientific(154, Down), Err(Range)));
    assert!(matches!(Rational32::ZERO.scientific(154, Down), Err(Range)));
    assert_eq!(
        Rational32::new(1, 3)?.fixed(154, Down)?.to_string(),
        format!("0.{}", "3".repeat(154))
    );
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn narrow_after_parsing() -> Result<(), ConversionError> {
    use numkit::Rational;
    for s in [
        "-.1(6)",
        "-2147483648000e-3",
        "25e-11",
        "1e-78",
        "-3.141(5926535897932384626433832795028841971693993751058209749445923078164)e-8",
        &format!(".({})", "09".repeat(77)),
        &format!("{}.(9)", Fixed256::<0>::MAX),
    ] {
        let x = Rational::parse_decimal(s)?;
        assert_eq!(Rational32::parse_decimal(s), Rational32::try_from(&x));
        assert_eq!(Rational64::parse_decimal(s), Rational64::try_from(&x));
        assert_eq!(Rational128::parse_decimal(s), Rational128::try_from(&x));
        assert_eq!(Rational256::parse_decimal(s), Rational256::try_from(&x));
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn matches_arbitrary_precision() -> Result<(), ConversionError> {
    use numkit::Rational;
    for x in [
        Rational256::ZERO,
        Rational256::from_integer(Fixed256::MIN),
        Rational256::new(Fixed256::MIN, [u64::MAX; 4])?,
        Rational256::new(Fixed256::from_i128(1), [u64::MAX; 4])?,
        Rational256::new(Fixed256::from_i128(-1), [3, 0, 0, 0])?,
        Rational256::parse_decimal("0.9995")?,
        Rational256::parse_decimal("-1.0995e4")?,
        Rational256::parse_decimal("-0.00001")?,
        Rational256::parse_decimal("0.01245")?,
    ] {
        let y = Rational::from(x);
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfUp,
            Rounding::HalfDown,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Up,
            Rounding::Down,
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::ZeroFiveUp,
        ] {
            for p in [0, 1, 2, 3, 75, 153] {
                if let Ok(t) = x.fixed(p, mode) {
                    assert_eq!(
                        t.to_string(),
                        y.fixed(p, mode)?.to_string(),
                        "{x} {mode:?} {p}"
                    );
                } else {
                    assert!(p > 75);
                }
                if let Ok(t) = x.percent(p, mode) {
                    assert_eq!(
                        t.to_string(),
                        y.percent(p, mode)?.to_string(),
                        "{x} {mode:?} {p}"
                    );
                } else {
                    assert!(p > 75);
                }
                assert_eq!(
                    x.scientific(p, mode)?.to_string(),
                    y.scientific(p, mode)?.to_string(),
                    "{x} {mode:?} {p}"
                );
            }
        }
    }
    let a = Rational::parse_decimal(&format!("1.245{}1", "0".repeat(500)))?;
    assert_eq!(a.fixed(2, Rounding::HalfEven)?.to_string(), "1.25");
    assert_eq!(a.scientific(2, Rounding::HalfEven)?.to_string(), "1.25E+0");
    assert_eq!(a.percent(0, Rounding::HalfEven)?.to_string(), "125%");
    assert!(matches!(a.fixed(usize::MAX, Rounding::Down), Err(Range)));
    assert!(matches!(
        a.scientific(numkit::Context::MAX_PRECISION, Rounding::Down),
        Err(Range)
    ));
    Ok(())
}
