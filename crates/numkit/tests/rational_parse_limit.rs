//! Count written integer and fraction digits before reduction, at every width.

use numkit::{
    ConversionError::{self, DivisionByZero, Invalid, Range},
    Rational32, Rational64, Rational128, Rational256,
};

#[test]
fn exact_limits_and_syntax() -> Result<(), ConversionError> {
    macro_rules! check {
        ($t:ty) => {{
            let parse = <$t>::parse_ratio_with_limit;
            for (s, digits, want) in [
                ("0", 1, "0"),
                ("-0", 1, "0"),
                ("+1", 1, "1"),
                ("-001", 3, "-1"),
                ("+001/00002", 8, "1/2"),
                ("-006/012", 6, "-1/2"),
                ("00/0004", 6, "0"),
            ] {
                assert_eq!(parse(s, digits)?.to_string(), want);
                assert_eq!(parse(s, digits - 1), Err(Range), "{s}");
                assert_eq!(parse(s, usize::MAX), s.parse::<$t>());
            }
            for s in [
                "", "-", "+", "1/", "/2", "1//3", "1/2/3", "1/+", "1/-2", " 1", "01 ", "0.5",
                "0.(3)", "1e3", "１/2", "-NaN",
            ] {
                assert_eq!(parse(s, 16), Err(Invalid), "{s}");
                assert_eq!(s.parse::<$t>(), Err(Invalid));
            }
            assert_eq!(parse("-1/000", 4), Err(DivisionByZero));
            assert_eq!(parse("-1/000", 3), Err(Range));
            assert_eq!(parse("???", 0), Err(Range));
            let padded = format!("{}1/2", "0".repeat(100_000));
            assert_eq!(parse(&padded, 16), Err(Range));
            assert_eq!(parse(&padded, 100_001), Err(Range));
            assert_eq!(parse(&padded, 100_002)?.to_string(), "1/2");
        }};
    }
    check!(Rational32);
    check!(Rational64);
    check!(Rational128);
    check!(Rational256);
    #[cfg(feature = "alloc")]
    check!(numkit::Rational);
    Ok(())
}

#[test]
fn reduction_and_component_limits() -> Result<(), ConversionError> {
    let parse = Rational32::parse_ratio_with_limit;
    assert_eq!(
        parse("-4294967296/2", 11)?,
        Rational32::from_integer(i32::MIN)
    );
    assert_eq!(parse("4294967296/2", 11), Err(Range));
    // 10^154 fits in 512 bits. Both 155-digit components count in full.
    let n = format!("1{}", "0".repeat(154));
    let pair = format!("{n}/{n}");
    assert_eq!(parse(&pair, 309), Err(Range));
    assert_eq!(parse(&pair, 310)?, Rational32::ONE);
    // The same length can exceed the bounded component width before reduction.
    let n = "9".repeat(155);
    let pair = format!("{n}/{n}");
    #[cfg(not(feature = "alloc"))]
    assert_eq!(Rational256::parse_ratio_with_limit(&pair, 310), Err(Range));
    #[cfg(feature = "alloc")]
    assert_eq!(
        Rational256::parse_ratio_with_limit(&pair, 310)?,
        Rational256::ONE
    );
    #[cfg(feature = "alloc")]
    {
        use numkit::Rational;
        assert_eq!(Rational::parse_ratio_with_limit(&pair, 310)?, Rational::ONE);
        assert_eq!(Rational::parse_ratio_with_limit(&pair, 309), Err(Range));
    }
    Ok(())
}

#[test]
fn signed_padded_fractions_agree_with_integer_construction() -> Result<(), ConversionError> {
    for n in -37..=37 {
        for d in 1..=31 {
            let text = format!("{n:+05}/{d:03}");
            let want = Rational32::new(n, d)?;
            macro_rules! check {
                ($t:ty) => {{
                    assert_eq!(<$t>::parse_ratio_with_limit(&text, 6), Err(Range));
                    assert_eq!(<$t>::parse_ratio_with_limit(&text, 7)?, <$t>::from(want));
                }};
            }
            check!(Rational32);
            check!(Rational64);
            check!(Rational128);
            check!(Rational256);
            #[cfg(feature = "alloc")]
            check!(numkit::Rational);
        }
    }
    Ok(())
}
