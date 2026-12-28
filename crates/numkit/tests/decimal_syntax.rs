//! Byte-level diagnostics are independent of destination limits.

use numkit::{
    Bid32, Bid64, ConversionError, Fixed64, Rounding, Status,
    batch::BatchError,
    syntax::{Cause, Error, check_decimal},
};

#[test]
fn offsets_cause_and_end_of_field() {
    const BAD: Result<(), Error> = check_decimal("-1.20e-");
    assert_eq!(
        BAD,
        Err(Error {
            offset: 7,
            cause: Cause::MissingExponent
        })
    );
    for (s, offset, cause) in [
        ("", 0, Cause::MissingCoefficient),
        ("+", 1, Cause::MissingCoefficient),
        ("-.", 2, Cause::MissingCoefficient),
        (".e+3", 1, Cause::MissingCoefficient),
        ("e", 0, Cause::MissingCoefficient),
        ("1 2", 1, Cause::InvalidCoefficient),
        ("-1.2é", 4, Cause::InvalidCoefficient),
        ("1.23.4", 4, Cause::RepeatedPoint),
        ("1e", 2, Cause::MissingExponent),
        ("0.e+", 4, Cause::MissingExponent),
        ("1E++9", 3, Cause::InvalidExponent),
        ("0e0e0", 3, Cause::InvalidExponent),
        ("1e-1🦀", 4, Cause::InvalidExponent),
        ("1e9223372036854775808x", 21, Cause::InvalidExponent),
        ("-Infinit", 8, Cause::InvalidSpecial),
        ("inf_", 3, Cause::InvalidSpecial),
        ("infinity0", 8, Cause::InvalidSpecial),
        ("+sNa", 4, Cause::InvalidSpecial),
        ("Na🦀", 2, Cause::InvalidSpecial),
        ("-SnAn12.0", 7, Cause::InvalidPayload),
        ("NaN+1", 3, Cause::InvalidPayload),
    ] {
        assert_eq!(check_decimal(s), Err(Error { offset, cause }), "{s}");
        assert!(s.is_char_boundary(offset));
    }
}

#[test]
fn valid_syntax_includes_specials_and_unbounded_digit_counts() {
    for s in [
        "-inF",
        "+INFINITY",
        "nAn",
        "SnAn123",
        ".25",
        "1.",
        "-1.e-0",
        "0E+1",
    ] {
        assert_eq!(check_decimal(s), Ok(()), "{s}");
    }
    let long = "9".repeat(100_000);
    for s in [
        format!("NaN{long}"),
        format!("1e-{long}"),
        format!("{long}."),
    ] {
        assert_eq!(check_decimal(&s), Ok(()));
        assert!(Bid32::parse_exact(&s).is_err());
    }
    let invalid = format!("-sNaN{long}!");
    assert_eq!(
        check_decimal(&invalid),
        Err(Error {
            offset: 100_005,
            cause: Cause::InvalidPayload
        })
    );
}

#[test]
fn diagnose_only_the_invalid_row() {
    let fields = ["0", "1e-2x", "?"];
    let row = (Bid64::ONE, Status::EMPTY);
    let mut out = [row; 3];
    let error = Bid64::batch_parse_round(&fields, &mut out, Rounding::HalfEven).unwrap_err();
    assert_eq!(
        error,
        BatchError::Row {
            index: 1,
            error: ConversionError::Invalid
        }
    );
    assert_eq!(
        error.syntax_error(&fields),
        Some(Error {
            offset: 4,
            cause: Cause::InvalidExponent
        })
    );
    assert_eq!(error.syntax_error(&[]), None);
    assert_eq!(out, [(Bid64::ZERO, Status::EMPTY), row, row]);
    assert_eq!(BatchError::Length.syntax_error(&fields), None);
    let mut out = [Fixed64::<2>::ZERO];
    let error = Fixed64::batch_parse_exact(&["0.001"], &mut out).unwrap_err();
    assert_eq!(error.syntax_error(&["?"]), None);
    let valid = ["1e99999999999999999999"];
    let error = Fixed64::batch_parse_exact(&valid, &mut out).unwrap_err();
    assert_eq!(error.syntax_error(&valid), None);
}

#[test]
fn short_fields_match_scalar_grammar() {
    // These fields cannot exceed the payload or exponent capacity of Bid64.
    const ALPHABET: &[u8] = b"09.+-exiNfsa";
    fn visit(s: &mut String, depth: u8) {
        assert_eq!(
            check_decimal(s).is_ok(),
            Bid64::parse_round(s, Rounding::HalfEven).is_ok(),
            "{s:?}"
        );
        if depth > 0 {
            for &b in ALPHABET {
                s.push(char::from(b));
                visit(s, depth - 1);
                s.pop();
            }
        }
    }
    visit(&mut String::new(), 5);
}

#[test]
fn ascii_substitutions_match_scalar_grammar() {
    for text in ["-123.4e-5", "+Infinity", "-sNaN42", "iNf", "NaN123"] {
        for index in 0..text.len() {
            for b in 0..=127 {
                let mut field = text.to_owned();
                field.replace_range(index..=index, &char::from(b).to_string());
                assert_eq!(
                    check_decimal(&field).is_ok(),
                    Bid64::parse_round(&field, Rounding::HalfEven).is_ok(),
                    "{field:?}"
                );
            }
        }
    }
}
