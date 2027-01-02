//! Prepare a nullable JSON field for a NUMERIC(20, 2) column without rounding its value.
use std::error::Error;

use numkit::{Context, ConversionError, Decimal, Status};

// This feed's contract. Count quotes, escapes and whitespace before decoding.
const MAX_FIELD_BYTES: usize = 128;

fn parse_amount(field: &[u8]) -> Result<Option<Decimal>, Box<dyn Error>> {
    if field.len() > MAX_FIELD_BYTES {
        return Err(ConversionError::Range.into());
    }
    // Read the original token before a JSON decoder can convert it to f64.
    let Some(value) = Decimal::from_json(field)? else {
        return Ok(None);
    };
    if !value.is_finite() {
        return Err(ConversionError::NonFinite.into());
    }
    // A short token can specify a very large power of ten. Check the
    // stored exponent, which accounts for fractional digits, even on zero.
    if value.precision() > 38 || !(-38..=38).contains(&value.exponent()) {
        return Err(ConversionError::Range.into());
    }
    Ok(Some(value))
}

fn amount(field: &[u8]) -> Result<Option<String>, Box<dyn Error>> {
    let Some(value) = parse_amount(field)? else {
        return Ok(None);
    };
    // A fresh context keeps one row's flags from affecting the next.
    // Discarding trailing zeros is fine. Reject any change in value.
    let mut ctx = Context::new(20)?;
    ctx.traps = Status::INVALID_OPERATION | Status::INEXACT;
    let cents = ctx.quantize(&value, 2);
    ctx.check()?;
    Ok(Some(cents.postgres_text(None)?))
}

fn main() -> Result<(), Box<dyn Error>> {
    for (field, expected) in [
        ("9007199254740993.01", Some("9007199254740993.01")),
        (r#""12.340""#, Some("12.34")),
        ("null", None),
    ] {
        let text = amount(field.as_bytes())?;
        println!("{field} -> {}", text.as_deref().unwrap_or("NULL"));
        assert_eq!(text.as_deref(), expected);
    }
    assert!(amount(b"12.345").is_err());
    assert!(amount(b"1000000000000000000.00").is_err());
    assert!(amount(br#""NaN""#).is_err());

    let padded = format!("{:>MAX_FIELD_BYTES$}", "null");
    assert!(amount(padded.as_bytes())?.is_none());
    assert!(amount(format!(" {padded}").as_bytes()).is_err());
    let digits = format!("1.{}", "0".repeat(37));
    assert_eq!(amount(digits.as_bytes())?.as_deref(), Some("1.00"));
    assert!(amount(format!("{digits}0").as_bytes()).is_err());
    for field in ["0e-38", "0e38"] {
        assert_eq!(amount(field.as_bytes())?.as_deref(), Some("0.00"));
    }
    // A valid input can still be too small to store exactly in cents.
    assert!(parse_amount(b"1e-38")?.is_some());
    assert!(amount(b"1e-38").is_err());
    // Test rejection at the input boundary, before any conversion to cents.
    for field in [
        "0.0e-38",
        "0e39",
        "1e-100000000",
        "1e100000000",
        "0e100000000",
        r#""1\u0065+39""#,
    ] {
        assert!(
            matches!(
                parse_amount(field.as_bytes()),
                Err(error) if error.downcast_ref() == Some(&ConversionError::Range)
            ),
            "{field}"
        );
    }
    Ok(())
}
