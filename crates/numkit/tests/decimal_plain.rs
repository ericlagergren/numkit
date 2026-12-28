//! Exact exponent-free Decimal output with bounded storage.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal, MAX_EXPONENT};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn every_capacity_and_signed_zero() -> Test {
    for (literal, expected) in [
        ("0", "0"),
        ("-0.0000", "-0.0000"),
        ("0e-7", "0.0000000"),
        ("-0e9", "-0"),
        ("-0", "-0"),
        ("1.23e3", "1230"),
        ("-1.20e-8", "-0.0000000120"),
        ("00042.00100", "42.00100"),
        ("-.5", "-0.5"),
        ("123e-3", "0.123"),
        ("123e-2", "1.23"),
        ("123e-4", "0.0123"),
        ("-42.", "-42"),
        ("1e12", "1000000000000"),
    ] {
        let x = literal.parse::<Decimal>()?;
        assert_eq!(x.plain_len()?, expected.len());
        for len in 0..=expected.len() + 2 {
            let mut bytes = [0xa5; 24];
            let result = x.write_plain(&mut bytes[..len]);
            if len < expected.len() {
                assert_eq!(result, Err(ConversionError::Range));
                assert_eq!(bytes, [0xa5; 24]);
            } else {
                let text = result?;
                assert_eq!(text, expected);
                let parsed = text.parse::<Decimal>()?;
                assert_eq!(parsed, x);
                assert_eq!(parsed.is_sign_negative(), x.is_sign_negative());
                assert_eq!(parsed.exponent(), x.exponent().min(0));
                assert!(bytes[expected.len()..].iter().all(|&v| v == 0xa5));
            }
        }
    }
    Ok(())
}

#[test]
fn special_values_leave_storage_untouched() -> Test {
    for literal in ["Infinity", "-inf", "NaN", "-NaN42", "sNaN987654321"] {
        let x = literal.parse::<Decimal>()?;
        let mut out = [b'!'; 32];
        assert_eq!(x.plain_len(), Err(ConversionError::NonFinite));
        assert_eq!(x.write_plain(&mut out), Err(ConversionError::NonFinite));
        assert_eq!(out, [b'!'; 32]);
    }
    Ok(())
}

#[test]
fn extreme_exponents_require_no_expansion() -> Test {
    let mut out = [0x80; 16];
    let limit = MAX_EXPONENT + Context::MAX_PRECISION as i64;
    for (literal, required) in [
        (format!("1e{limit}"), limit + 1),
        (format!("-1e-{limit}"), limit + 3),
        (format!("0e-{limit}"), limit + 2),
    ] {
        let x = literal.parse::<Decimal>()?;
        if let Ok(n) = isize::try_from(required) {
            assert_eq!(x.plain_len()?, n as usize);
        } else {
            assert_eq!(x.plain_len(), Err(ConversionError::Range));
        }
        assert_eq!(x.write_plain(&mut out), Err(ConversionError::Range));
        assert_eq!(out, [0x80; 16]);
    }
    let z = format!("-0e{limit}").parse::<Decimal>()?;
    assert_eq!(z.plain_len()?, 2);
    assert_eq!(z.write_plain(&mut out)?, "-0");
    Ok(())
}

#[test]
fn limb_boundaries_and_long_coefficients() -> Test {
    for n in [18i32, 19, 20, 37, 38, 39, 40, 56, 57, 58, 100_000] {
        let digits = format!("1{}20", "0".repeat((n - 3) as usize));
        for places in [-4, 0, 1, 19, n - 1, n, n + 3] {
            let x = format!("{digits}e{}", -places).parse::<Decimal>()?;
            let expected = if places <= 0 {
                format!("{digits}{}", "0".repeat((-places) as usize))
            } else if places < n {
                let mut s = digits.clone();
                s.insert((n - places) as usize, '.');
                s
            } else {
                format!("0.{}{digits}", "0".repeat((places - n) as usize))
            };
            let len = expected.len();
            assert_eq!(x.plain_len()?, len);
            let mut buf = vec![0xff; len];
            assert_eq!(
                x.write_plain(&mut buf[..len - 1]),
                Err(ConversionError::Range)
            );
            assert!(buf.iter().all(|b| *b == 0xff));
            assert_eq!(x.write_plain(&mut buf)?, expected);
        }
    }
    Ok(())
}
