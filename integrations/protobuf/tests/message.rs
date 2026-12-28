//! Bytes, grammar and conversions of google.type.Decimal.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{
    Bid32, Bid128, ConversionError, Decimal, DecimalOperand, Fixed64, Fixed128, Numeric, Rounding,
    Scaled256,
};
use numkit_protobuf::GoogleDecimal;
use prost::{Message, Name};

fn message(value: &str) -> GoogleDecimal {
    GoogleDecimal {
        value: value.into(),
    }
}

fn wire(value: &impl DecimalOperand) -> String {
    GoogleDecimal::new(value).unwrap().value
}

/// Written by Python protobuf 7.37.1 with googleapis-common-protos 1.76.0,
/// `decimal_pb2.Decimal(value=text).SerializeToString()`.
const PYTHON: &[(&str, &[u8])] = &[
    ("0", b"\n\x010"),
    ("-0", b"\n\x02-0"),
    ("2.5", b"\n\x032.5"),
    ("2.5E+8", b"\n\x062.5E+8"),
    ("-123.45", b"\n\x07-123.45"),
    ("1.50", b"\n\x041.50"),
    ("1E-7", b"\n\x041E-7"),
    ("5E+3", b"\n\x045E+3"),
];

#[test]
fn match_python_messages() {
    for &(text, bytes) in PYTHON {
        let value: Decimal = text.parse().unwrap();
        let wire = GoogleDecimal::new(&value).unwrap();
        assert_eq!(wire.encode_to_vec(), bytes, "{text}");
        assert_eq!(GoogleDecimal::decode(bytes).unwrap(), wire);
        assert!(
            wire.to_exact::<Decimal>()
                .unwrap()
                .total_cmp(&value)
                .is_eq()
        );
    }
    // A default message has no bytes and reads as zero.
    assert_eq!(GoogleDecimal::default().encode_to_vec(), b"");
    let zero = GoogleDecimal::decode(&b""[..]).unwrap();
    assert_eq!(zero.to_exact::<Fixed64<2>>().unwrap().raw(), 0);
    // Any.Pack writes this URL.
    assert_eq!(
        GoogleDecimal::type_url(),
        "type.googleapis.com/google.type.Decimal"
    );
}

#[test]
fn apply_the_documented_normalizations() {
    // The pairs come from the comments in google/type/decimal.proto.
    for (text, normal) in [
        ("+2.5", "2.5"),
        (".5", "0.5"),
        ("2.5e8", "2.5E+8"),
        ("2.5E0", "2.5"),
        ("2.5E-1", "0.25"),
        ("", "0"),
        // Trailing zeros may stay. Leading zeros carry nothing.
        ("2.500", "2.500"),
        ("007.0", "7.0"),
        ("5.", "5"),
        ("-.0", "-0.0"),
    ] {
        let value: Decimal = message(text).to_exact().unwrap();
        assert_eq!(GoogleDecimal::new(&value).unwrap().value, normal, "{text}");
    }
}

/// [Sign] Significand [Exponent] from the comments in decimal.proto.
fn in_grammar(text: &[u8]) -> bool {
    fn digits(text: &[u8]) -> bool {
        text.iter().all(u8::is_ascii_digit)
    }
    let sign = |x: &[u8]| x.first().is_some_and(|b| b"+-".contains(b)) as usize;
    if text.is_empty() {
        return true;
    }
    let text = &text[sign(text)..];
    let mark = text.iter().position(|b| b"eE".contains(b));
    let (significand, exponent) = text.split_at(mark.unwrap_or(text.len()));
    if let Some((_, exponent)) = exponent.split_first() {
        let exponent = &exponent[sign(exponent)..];
        if exponent.is_empty() || !digits(exponent) {
            return false;
        }
    }
    let point = significand.iter().position(|&b| b == b'.');
    let (integer, fraction) = significand.split_at(point.unwrap_or(significand.len()));
    let fraction = fraction.get(1..).unwrap_or_default();
    digits(integer) && digits(fraction) && integer.len() + fraction.len() > 0
}

#[test]
fn accept_exactly_the_grammar() {
    let alphabet = b"+-07.eE";
    let mut accepted = 0;
    for len in 0..=6 {
        for mut n in 0..alphabet.len().pow(len) {
            let mut text = Vec::new();
            for _ in 0..len {
                text.push(alphabet[n % alphabet.len()]);
                n /= alphabet.len();
            }
            let expected = in_grammar(&text);
            let text = String::from_utf8(text).unwrap();
            let read = message(&text).to_exact::<Decimal>();
            assert_eq!(read.is_ok(), expected, "{text}");
            accepted += usize::from(expected);
        }
    }
    assert!(accepted > 1000);
}

#[test]
fn reject_text_outside_the_grammar() {
    for text in [
        "NaN",
        "nan",
        "sNaN",
        "-NaN1",
        "Infinity",
        "inf",
        "-Inf",
        "1,5",
        "1,000",
        "1_000",
        " 1",
        "1 ",
        "1\n",
        "0x1",
        "1f",
        "\u{0661}",
        "\u{2212}1",
        "1\0",
        "1/2",
        "null",
    ] {
        assert_eq!(
            message(text).to_exact::<Decimal>(),
            Err(ConversionError::Invalid),
            "{text}"
        );
        assert_eq!(
            message(text).to_rounded::<Bid128>(Rounding::HalfEven),
            Err(ConversionError::Invalid),
        );
    }
}

#[test]
fn check_range_and_exactness() {
    type Money = Numeric<4, 2>;
    let exact = |text| message(text).to_exact::<Money>().map(|x| x.to_string());
    assert_eq!(exact("12.5"), Ok("12.50".into()));
    assert_eq!(exact("1.25e1"), Ok("12.50".into()));
    assert_eq!(exact("12.500"), Ok("12.50".into()));
    assert_eq!(exact("12.505"), Err(ConversionError::Inexact));
    assert_eq!(exact("100"), Err(ConversionError::Range));
    // Fixed point has one zero.
    assert_eq!(exact("-0"), Ok("0.00".into()));
    let round = |text, mode| {
        message(text)
            .to_rounded::<Money>(mode)
            .map(|x| x.to_string())
    };
    assert_eq!(round("12.505", Rounding::HalfEven), Ok("12.50".into()));
    assert_eq!(round("12.505", Rounding::Up), Ok("12.51".into()));
    assert_eq!(round("99.999", Rounding::Up), Err(ConversionError::Range));

    let word: Bid128 = message("-0.00").to_exact().unwrap();
    assert_eq!(word.to_bits(), 0xb03c0000000000000000000000000000);
    assert_eq!(
        message("12345678").to_exact::<Bid32>(),
        Err(ConversionError::Inexact)
    );
    let word: Bid32 = message("12345678").to_rounded(Rounding::HalfEven).unwrap();
    assert_eq!(word.to_string(), "1.234568E+7");

    // A runtime scale holds the exponent. Nothing expands it into digits.
    let wide: Scaled256 = message("-7E+400").to_exact().unwrap();
    assert_eq!(wire(&wide), "-7E+400");
    assert!(message("7E+2147483800").to_exact::<Scaled256>().is_err());
    for text in ["1e999999999999", "1e99999999999999999999999", "-7E+400"] {
        assert!(message(text).to_exact::<Fixed128<2>>().is_err());
        assert!(
            message(text)
                .to_rounded::<Fixed128<2>>(Rounding::Down)
                .is_err()
        );
    }
}

#[test]
fn refuse_to_write_special_values() {
    for value in [Bid128::INFINITY, Bid128::NAN, -Bid128::INFINITY] {
        assert_eq!(GoogleDecimal::new(&value), Err(ConversionError::NonFinite));
    }
}

#[derive(Clone, PartialEq, Message)]
struct Quote {
    #[prost(message, optional, tag = "1")]
    price: Option<GoogleDecimal>,
    #[prost(message, repeated, tag = "2")]
    levels: Vec<GoogleDecimal>,
}

#[test]
fn nest_in_other_messages() {
    let quote = Quote {
        price: Some(message("2.5")),
        levels: vec![message(""), message("-1")],
    };
    // Hand encoded. Field 1 and 2 are length delimited, so tags 0a and 12.
    let bytes = b"\x0a\x05\x0a\x032.5\x12\x00\x12\x04\x0a\x02-1";
    assert_eq!(quote.encode_to_vec(), bytes);
    assert_eq!(Quote::decode(&bytes[..]).unwrap(), quote);
    // An absent price differs from a zero price.
    assert_eq!(Quote::decode(&b""[..]).unwrap().price, None);
}

#[test]
fn reject_malformed_messages() {
    for bytes in [
        // Truncated text, a missing length and an oversized length.
        &b"\x0a\x042.5"[..],
        b"\x0a",
        b"\x0a\xff\xff\xff\xff\xff\xff\xff\xff\xff\x01",
        // A varint where the field needs bytes, and invalid UTF-8.
        b"\x08\x01",
        b"\x0a\x01\xff",
    ] {
        assert!(GoogleDecimal::decode(bytes).is_err(), "{bytes:x?}");
    }
    // Protobuf readers skip unknown fields and keep the last value.
    let read = GoogleDecimal::decode(&b"\x0a\x011\x10\x07\x0a\x012"[..]).unwrap();
    assert_eq!(read, message("2"));
}
