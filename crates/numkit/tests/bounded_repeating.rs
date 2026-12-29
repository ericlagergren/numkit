//! Caller-owned exact decimal text with minimal periods.
use numkit::{ConversionError, Fixed256, Rational32, Rational64, Rational128, Rational256};

type Test = Result<(), ConversionError>;

#[test]
fn every_buffer_boundary() -> Test {
    for (n, d, places, finite, expected) in [
        (0, 37, 0, true, "0"),
        (-22, 1, 0, true, "-22"),
        (1, 2, 1, true, "0.5"),
        (125, 50, 1, true, "2.5"),
        (1, 625, 4, true, "0.0016"),
        (1, 200, 3, true, "0.005"),
        (-7, 6, 1, false, "-1.1(6)"),
        (22, 7, 0, false, "3.(142857)"),
        (1, 333, 0, false, "0.(003)"),
        (1, 28, 2, false, "0.03(571428)"),
        (1, 90, 1, false, "0.0(1)"),
    ] {
        let x = Rational32::new(n, d)?;
        macro_rules! check {
            ($ty:ty) => {{
                let value = <$ty>::from(x);
                assert_eq!(value.decimal_places(), (places, finite));
                assert_eq!(<$ty>::parse_decimal(expected)?, value);
                for capacity in 0..=expected.len() + 2 {
                    let mut out = [0xa5; 24];
                    let result = value.write_repeating_decimal(&mut out[..capacity]);
                    if capacity < expected.len() {
                        assert_eq!(result, Err(ConversionError::Range));
                        assert_eq!(out, [0xa5; 24]);
                    } else {
                        assert_eq!(result?, expected);
                        assert!(out[expected.len()..].iter().all(|b| *b == 0xa5));
                    }
                }
            }};
        }
        check!(Rational32);
        check!(Rational64);
        check!(Rational128);
        check!(Rational256);
    }
    Ok(())
}

#[test]
fn signed_minima() -> Test {
    let mut buf = [0; 78];
    macro_rules! check {
        ($value:expr) => {{
            let x = $value;
            assert_eq!(x.write_repeating_decimal(&mut buf)?, x.to_string());
        }};
    }
    check!(Rational32::from_integer(i32::MIN));
    check!(Rational64::from_integer(i64::MIN));
    check!(Rational128::from_integer(i128::MIN));
    check!(Rational256::from_integer(Fixed256::MIN));
    Ok(())
}

#[test]
fn wide_prefix_and_long_period() -> Test {
    let one = Fixed256::from_i128(1);
    let finite = Rational256::new(one, [0, 0, 0, 1 << 63])?;
    let repeating = Rational256::new(one, [0, 0, 0, 3 << 62])?;
    assert_eq!(finite.decimal_places(), (255, true));
    assert_eq!(repeating.decimal_places(), (254, false));
    let mut buf = [0; 259];
    let s = finite.write_repeating_decimal(&mut buf)?;
    assert_eq!(s.len(), 257);
    assert!(s.ends_with('5'));
    let t = repeating.write_repeating_decimal(&mut buf)?;
    assert_eq!(t.len(), 259);
    assert!(t.ends_with("(3)"));
    assert!(
        t[2..256]
            .bytes()
            .map(|b| b - b'0')
            .eq(repeating.decimal_digits().take(254))
    );
    let x = Rational32::new(1, 983)?;
    let mut buf = [b'!'; 986];
    assert_eq!(
        x.write_repeating_decimal(&mut buf[..985]),
        Err(ConversionError::Range)
    );
    assert_eq!(buf, [b'!'; 986]);
    let u = x.write_repeating_decimal(&mut buf)?;
    assert_eq!(u.len(), 986);
    assert!(u.starts_with("0.(001") && u.ends_with(')'));
    // The writer accepts arbitrary caller storage. Without an allocator
    // the parser works on at most 154 digits.
    assert!(
        u[3..985]
            .bytes()
            .map(|d| d - b'0')
            .eq(x.decimal_digits().take(982))
    );
    let mut copy = [0; 986];
    macro_rules! check_period {
        ($ty:ty) => {{
            let v = <$ty>::from(x);
            assert_eq!(v.write_repeating_decimal(&mut copy)?, u);
            #[cfg(feature = "alloc")]
            assert_eq!(<$ty>::parse_decimal(u)?, v);
            #[cfg(not(feature = "alloc"))]
            assert_eq!(<$ty>::parse_decimal(u), Err(ConversionError::Range));
        }};
    }
    check_period!(Rational32);
    check_period!(Rational64);
    check_period!(Rational128);
    check_period!(Rational256);
    let huge = Rational256::new(Fixed256::MIN, [u64::MAX; 4])?;
    let mut buf = [0xfa; 128];
    assert_eq!(
        huge.write_repeating_decimal(&mut buf),
        Err(ConversionError::Range)
    );
    assert_eq!(buf, [0xfa; 128]);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn matches_allocating_formatter() -> Test {
    use numkit::Rational;
    let mut out = [0; 128];
    for d in 1..=113 {
        for n in -16..=16 {
            let x = Rational32::new(n, d)?;
            let exact = Rational::from(x);
            let text = exact.to_repeating_decimal(120)?;
            assert_eq!(x.decimal_places(), exact.decimal_places());
            assert_eq!(x.write_repeating_decimal(&mut out)?, text);
            assert_eq!(
                Rational256::from(x).write_repeating_decimal(&mut out)?,
                text
            );
        }
    }
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn wide_mixed_period_round_trip() -> Test {
    use numkit::Rational;

    // -1/(2^200 * 983) has a 200-digit prefix and a 982-digit period.
    // Exercise wide division both before and throughout the period.
    let x = Rational256::new(Fixed256::from_i128(-1), [0, 0, 0, 983 << 8])?;
    assert_eq!(x.decimal_places(), (200, false));
    let mut out = [0xa5; 1188];
    assert_eq!(
        x.write_repeating_decimal(&mut out[..1186]),
        Err(ConversionError::Range)
    );
    assert_eq!(out, [0xa5; 1188]);
    let written = x.write_repeating_decimal(&mut out)?;
    assert_eq!(written.len(), 1187);
    assert!(written.starts_with("-0.") && written[203..].starts_with('('));
    let exact = Rational::from(x);
    assert_eq!(written, exact.to_repeating_decimal(1183)?);
    assert_eq!(Rational::parse_decimal(written)?, exact);
    assert_eq!(Rational256::parse_decimal(written)?, x);
    assert_eq!(out[1187], 0xa5);
    Ok(())
}
