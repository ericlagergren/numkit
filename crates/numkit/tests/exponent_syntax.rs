//! A saturated exponent still has to be a complete signed integer.

use numkit::{Bid64, ConversionError, Dpd128, ParseError, Rounding, Status, batch::BatchError};

const MODE: Rounding = Rounding::HalfEven;

#[test]
fn reject_invalid_bytes_after_overflow() {
    const BAD: Result<(Bid64, Status), ParseError> =
        Bid64::const_parse_round("1e+9223372036854775808x", MODE);
    assert_eq!(BAD, Err(ParseError));
    for e in [
        "9223372036854775808",
        "-9223372036854775809",
        &"9".repeat(1024),
    ] {
        for suffix in ["x", "+", "-", " ", ".0", "e2", "１", "\0"] {
            let text = format!("1e{e}{suffix}");
            assert_eq!(Bid64::parse_round(&text, MODE), Err(ParseError), "{text}");
            assert_eq!(
                Dpd128::const_parse_round(&text, MODE),
                Err(ParseError),
                "{text}"
            );
        }
    }
}

#[test]
fn batch_stops_at_malformed_exponent() {
    let row = (Bid64::ONE, Status::EMPTY);
    let mut out = [row; 3];
    let fields = ["0", "1e-999999999999999999999xxx", "0"];
    assert_eq!(
        Bid64::batch_parse_round(&fields, &mut out, MODE),
        Err(BatchError::Row {
            index: 1,
            error: ConversionError::Invalid
        })
    );
    assert_eq!(out, [(Bid64::ZERO, Status::EMPTY), row, row]);
}

#[cfg(feature = "alloc")]
#[test]
fn context_reports_conversion_syntax() {
    for s in ["0e+9223372036854775808!", "1e-9223372036854775809.0"] {
        let mut cx = numkit::Context::DECIMAL64;
        assert!(cx.parse(s).is_nan());
        assert_eq!(
            cx.status(),
            Status::CONVERSION_SYNTAX | Status::INVALID_OPERATION
        );
    }
}

#[test]
fn complete_exponents_still_saturate() -> Result<(), ParseError> {
    let huge = "9".repeat(1024);
    let (x, status) = Bid64::parse_round(&format!("1e+{huge}"), MODE)?;
    assert!(x.is_infinite() && status.contains(Status::OVERFLOW));
    let (x, status) = Dpd128::parse_round(&format!("-1e-{huge}"), MODE)?;
    assert!(x.is_zero() && x.is_sign_negative() && status.contains(Status::UNDERFLOW));
    let (x, status) = Bid64::parse_round(&format!("1e-{}0", "0".repeat(1024)), MODE)?;
    assert_eq!((x, status), (Bid64::ONE, Status::EMPTY));
    Ok(())
}
