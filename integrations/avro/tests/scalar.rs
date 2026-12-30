//! Unscaled integers checked against fastavro and Python.
#![allow(clippy::unwrap_used, reason = "a failure here should fail the test")]

use numkit::{
    Bid128, Context, ConversionError, Convert, Decimal, Fixed64, Numeric, Rounding, Scaled256,
};
use numkit_avro::AvroDecimal;

fn hex(text: &str) -> Vec<u8> {
    (0..text.len())
        .step_by(2)
        .map(|i| u8::from_str_radix(&text[i..i + 2], 16).unwrap())
        .collect()
}

fn decimal(text: &str) -> Decimal {
    text.parse().unwrap()
}

/// Written by fastavro 1.14.0 with `schemaless_writer`, without the length
/// prefix of bytes. Size zero stands for bytes.
const FASTAVRO: &[(usize, usize, usize, &str, &str)] = &[
    (0, 4, 2, "0", "00"),
    (0, 4, 2, "-0", "00"),
    (0, 4, 2, "1", "64"),
    (0, 4, 2, "1.27", "7f"),
    (0, 4, 2, "1.28", "0080"),
    (0, 4, 2, "-1.29", "ff7f"),
    (0, 4, 2, "-2.56", "ff00"),
    (0, 4, 2, "99.99", "270f"),
    (0, 4, 2, "-99.99", "d8f1"),
    (
        0,
        38,
        10,
        "1234567890123456789012345678.0123456789",
        "0949b0f6f0023313c449904ecc674515",
    ),
    (
        0,
        38,
        0,
        "-99999999999999999999999999999999999999",
        "b4c4b357a5793b85f675ddc000000001",
    ),
    (2, 4, 2, "99.99", "270f"),
    (2, 4, 2, "-0.01", "ffff"),
    (16, 38, 10, "-1.5", "fffffffffffffffffffffffc81ee2a00"),
    (
        16,
        38,
        0,
        "99999999999999999999999999999999999999",
        "4b3b4ca85a86c47a098a223fffffffff",
    ),
    // More than the 76 digits of the bounded types.
    (
        0,
        100,
        50,
        "-99999999999999999999999999999999999999999999999999.99999999999999999999999999999999999999999999999999",
        "edb652da6b3c8314f4d87b3b31f40c7531bf71dee583554dbcf757d170f0000000000000000000000001",
    ),
];

fn column(size: usize, precision: usize, scale: usize) -> Result<AvroDecimal, ConversionError> {
    match size {
        0 => AvroDecimal::bytes(precision, scale),
        _ => AvroDecimal::fixed(size, precision, scale),
    }
}

#[test]
fn match_fastavro() {
    for &(size, precision, scale, text, bytes) in FASTAVRO {
        let column = column(size, precision, scale).unwrap();
        let value = decimal(text);
        let bytes = hex(bytes);
        assert_eq!(column.write(&value).unwrap(), bytes, "{text}");
        let read: Decimal = column.read(&bytes).unwrap();
        assert_eq!(read, value);
        // The schema fixes the exponent and has a single zero.
        assert_eq!(read.scale(), scale as i64);
        assert!(!read.is_zero() || !read.is_sign_negative());
    }
}

#[test]
fn use_minimal_bytes() {
    // i128 supplies the two's-complement bytes.
    let column = AvroDecimal::bytes(38, 0).unwrap();
    let wide = AvroDecimal::fixed(16, 38, 0).unwrap();
    for shift in 0..126 {
        for n in [(1i128 << shift) - 1, 1 << shift, (1 << shift) + 1] {
            for n in [n, -n] {
                let full = n.to_be_bytes();
                // Drop leading bytes while the remaining ones still sign-extend to n.
                let start = (0..16)
                    .rev()
                    .find(|&i| {
                        let rest = 8 * (15 - i) as u32 + 7;
                        n >> rest == n >> 127
                    })
                    .unwrap();
                assert_eq!(column.write(&Decimal::from(n)).unwrap(), full[start..]);
                assert_eq!(wide.write(&Decimal::from(n)).unwrap(), full);
                for i in 0..=start {
                    assert_eq!(column.read(&full[i..]), Ok(Decimal::from(n)));
                }
            }
        }
    }
}

#[test]
fn accept_redundant_sign_bytes() {
    // fastavro writes −1.28 with one byte more than it needs.
    let column = AvroDecimal::bytes(4, 2).unwrap();
    assert_eq!(column.read(&hex("ff80")), Ok(decimal("-1.28")));
    assert_eq!(column.write(&decimal("-1.28")).unwrap(), hex("80"));
    let mut bytes = vec![0; 1 << 20];
    bytes.push(5);
    assert_eq!(column.read(&bytes), Ok(decimal("0.05")));
}

#[test]
fn check_the_declaration() {
    for (precision, scale) in [
        (0, 0),
        (4, 5),
        (Context::MAX_PRECISION + 1, 0),
        (usize::MAX, usize::MAX),
    ] {
        assert_eq!(column(0, precision, scale), Err(ConversionError::Invalid));
        assert!(AvroDecimal::fixed(1 << 20, precision, scale).is_err());
    }
    assert!(AvroDecimal::bytes(4, 4).is_ok());
    // Python: len(str(2**(8*n-1) - 1)) - 1
    for (size, most) in [
        (1, 2),
        (2, 4),
        (3, 6),
        (4, 9),
        (8, 18),
        (12, 28),
        (16, 38),
        (32, 76),
        (33, 79),
    ] {
        assert!(AvroDecimal::fixed(size, most, 0).is_ok(), "{size}");
        assert_eq!(
            AvroDecimal::fixed(size, most + 1, 0),
            Err(ConversionError::Invalid)
        );
    }
    assert!(AvroDecimal::fixed(4_152_411, 10_000_000, 0).is_ok());
    assert!(AvroDecimal::fixed(4_152_411, 10_000_002, 0).is_err());
    assert!(AvroDecimal::fixed(0, 1, 0).is_err());
    // Memory limits the width when writing.
    let column = AvroDecimal::fixed(usize::MAX, 1, 0).unwrap();
    assert_eq!(column.write(&decimal("1")), Err(ConversionError::Range));
}

#[test]
#[cfg_attr(debug_assertions, ignore = "slow without optimization")]
fn above_ten_million_digits() {
    let digits = "7".repeat(10_000_001);
    let column = AvroDecimal::bytes(10_000_001, 0).unwrap();
    let x = decimal(&digits);
    assert_eq!(column.read(&column.write(&x).unwrap()), Ok(x));
}

#[test]
fn reject_bad_payloads() {
    let bytes = AvroDecimal::bytes(4, 2).unwrap();
    let fixed = AvroDecimal::fixed(4, 4, 2).unwrap();
    let read = |x: &AvroDecimal, text| x.read::<Decimal>(&hex(text));
    assert_eq!(read(&bytes, ""), Err(ConversionError::Invalid));
    for text in ["", "270f", "00270f", "000000270f"] {
        assert_eq!(read(&fixed, text), Err(ConversionError::Invalid));
    }
    // ±100.00, the widest two-byte integer and wider coefficients.
    for text in [
        "2710",
        "d8f0",
        "7fff",
        "8000",
        "010000",
        "80000000000000000000",
    ] {
        assert_eq!(read(&bytes, text), Err(ConversionError::Range), "{text}");
    }
    assert_eq!(read(&fixed, "00002710"), Err(ConversionError::Range));
    assert_eq!(
        bytes.read::<Decimal>(&vec![0x7f; 1 << 24]),
        Err(ConversionError::Range)
    );
    // The value fits the schema and not the destination.
    assert_eq!(
        bytes.read::<Fixed64<1>>(&[1]),
        Err(ConversionError::Inexact)
    );
}

#[test]
fn check_values_before_writing() {
    let column = AvroDecimal::bytes(4, 2).unwrap();
    let write = |text| column.write(&decimal(text));
    // Changing the scale is fine while the value stays the same.
    assert_eq!(write("1.2300"), Ok(vec![123]));
    assert_eq!(write("1.2E+1"), Ok(vec![0x04, 0xb0]));
    assert_eq!(write("0E+999999"), Ok(vec![0]));
    assert_eq!(write("0.001"), Err(ConversionError::Inexact));
    assert_eq!(write("99.999"), Err(ConversionError::Inexact));
    assert_eq!(write("1E-999999999999"), Err(ConversionError::Inexact));
    assert_eq!(write("100"), Err(ConversionError::Range));
    assert_eq!(write("-1E+999999999999"), Err(ConversionError::Range));
    for text in ["NaN", "sNaN1", "Infinity", "-Infinity"] {
        assert_eq!(write(text), Err(ConversionError::NonFinite));
        let word: Bid128 = text.parse().unwrap();
        assert_eq!(column.write(&word), Err(ConversionError::NonFinite));
    }
}

#[test]
fn round_only_on_request() {
    let column = AvroDecimal::bytes(4, 2).unwrap();
    let round = |text, mode| column.with_rounding(mode).write(&decimal(text));
    assert_eq!(round("1.245", Rounding::HalfEven), Ok(vec![124]));
    assert_eq!(round("1.245", Rounding::HalfUp), Ok(vec![125]));
    assert_eq!(round("-1.241", Rounding::Floor), Ok(vec![0x83]));
    assert_eq!(round("-0.001", Rounding::Down), Ok(vec![0]));
    assert_eq!(round("99.994", Rounding::HalfEven), Ok(hex("270f")));
    assert_eq!(
        round("99.995", Rounding::HalfEven),
        Err(ConversionError::Range)
    );
    assert_eq!(round("1.23", Rounding::Up), Ok(vec![123]));
}

#[test]
fn convert_numkit_types() {
    let column = AvroDecimal::bytes(9, 2).unwrap();
    let bytes = hex("ff7f");
    let value = Fixed64::<2>::from_raw(-129);
    assert_eq!(column.write(&value).unwrap(), bytes);
    assert_eq!(column.read(&bytes), Ok(value));
    let numeric: Numeric<9, 2> = column.read(&bytes).unwrap();
    assert_eq!(column.write(&numeric).unwrap(), bytes);
    let scaled: Scaled256 = column.read(&bytes).unwrap();
    assert_eq!(scaled.scale(), 2);
    assert_eq!(column.write(&scaled).unwrap(), bytes);
    let word: Bid128 = column.read(&bytes).unwrap();
    assert_eq!(word.to_string(), "-1.29");
    // Round after reading to use a coarser type.
    let exact: Decimal = column.read(&bytes).unwrap();
    let tenths = Fixed64::<1>::try_from_rounded(&exact, Rounding::HalfEven).unwrap();
    assert_eq!(tenths.raw(), -13);
}
