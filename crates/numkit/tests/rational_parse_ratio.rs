//! Integer and fraction input before reduction, at every width.

use numkit::{
    ConversionError::{self, DivisionByZero, Invalid, Range},
    Rational32, Rational64, Rational128, Rational256,
};

#[test]
fn padding_and_syntax() -> Result<(), ConversionError> {
    macro_rules! check {
        ($t:ty) => {{
            for (s, want) in [
                ("0", "0"),
                ("-0", "0"),
                ("+1", "1"),
                ("-001", "-1"),
                ("+001/00002", "1/2"),
                ("-006/012", "-1/2"),
                ("00/0004", "0"),
            ] {
                assert_eq!(s.parse::<$t>()?.to_string(), want);
            }
            for s in [
                "", "-", "+", "1/", "/2", "1//3", "1/2/3", "1/+", "1/-2", " 1", "01 ", "0.5",
                "0.(3)", "1e3", "１/2", "-NaN",
            ] {
                assert_eq!(s.parse::<$t>(), Err(Invalid), "{s}");
            }
            assert_eq!("-1/000".parse::<$t>(), Err(DivisionByZero));
            let padded = format!("{}1/2", "0".repeat(100_000));
            assert_eq!(padded.parse::<$t>()?.to_string(), "1/2");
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
fn reduction_and_component_widths() -> Result<(), ConversionError> {
    assert_eq!(
        "-4294967296/2".parse::<Rational32>()?,
        Rational32::from_integer(i32::MIN)
    );
    assert_eq!("4294967296/2".parse::<Rational32>(), Err(Range));
    // 10^154 fits in 512 bits.
    let n = format!("1{}", "0".repeat(154));
    let pair = format!("{n}/{n}");
    assert_eq!(pair.parse::<Rational32>()?, Rational32::ONE);
    // The same length can exceed the bounded component width before reduction.
    let n = "9".repeat(155);
    let pair = format!("{n}/{n}");
    #[cfg(not(feature = "alloc"))]
    assert_eq!(pair.parse::<Rational256>(), Err(Range));
    #[cfg(feature = "alloc")]
    {
        assert_eq!(pair.parse::<Rational256>()?, Rational256::ONE);
        assert_eq!(pair.parse::<numkit::Rational>()?, numkit::Rational::ONE);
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
                    assert_eq!(text.parse::<$t>()?, <$t>::from(want));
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
