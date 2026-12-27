//! Raw words checked against PyMongo and the bson crate.

use bson::{Decimal128, doc};
use numkit::{
    Bid128, ConversionError, DecimalConvert, Dpd128, Fixed64, Fixed256, Rounding, Scaled256, dec,
};
use numkit_bson::BsonDecimal;

/// Words written by PyMongo 4.20.3, most significant digit first.
/// `Decimal128(text).bid[::-1].hex()` prints each one.
const PYMONGO: &[(&str, u128)] = &[
    ("0", 0x30400000000000000000000000000000),
    ("-0", 0xb0400000000000000000000000000000),
    ("0.00", 0x303c0000000000000000000000000000),
    ("-0E-6176", 0x80000000000000000000000000000000),
    ("0E+6111", 0x5ffe0000000000000000000000000000),
    ("1", 0x30400000000000000000000000000001),
    ("1.0", 0x303e000000000000000000000000000a),
    ("1.00", 0x303c0000000000000000000000000064),
    ("-1.50", 0xb03c0000000000000000000000000096),
    ("1E+3", 0x30460000000000000000000000000001),
    ("1000", 0x304000000000000000000000000003e8),
    ("1E-6176", 1),
    (
        "9.999999999999999999999999999999999E+6144",
        0x5fffed09bead87c0378d8e63ffffffff,
    ),
    (
        "-9999999999999999999999999999999999",
        0xb041ed09bead87c0378d8e63ffffffff,
    ),
    (
        "1.000000000000000000000000000000000E+6144",
        0x5ffe314dc6448d9338c15b0a00000000,
    ),
    // The coefficient 2^112 needs the topmost of its 113 stored bits.
    (
        "5192296858534827628530496329220096",
        0x30410000000000000000000000000000,
    ),
    ("Infinity", 0x78000000000000000000000000000000),
    ("-Infinity", 0xf8000000000000000000000000000000),
    ("NaN", 0x7c000000000000000000000000000000),
    ("-NaN", 0xfc000000000000000000000000000000),
    ("sNaN", 0x7e000000000000000000000000000000),
    ("-sNaN", 0xfe000000000000000000000000000000),
];

#[test]
fn match_pymongo_words() {
    for &(text, bits) in PYMONGO {
        let value: Bid128 = text.parse().unwrap();
        let wire = Decimal128::from(BsonDecimal(value));
        assert_eq!(wire.bytes(), bits.to_le_bytes(), "{text}");
        assert_eq!(BsonDecimal::from(wire).0.to_bits(), bits, "{text}");
    }
}

#[test]
fn match_a_pymongo_document() {
    // bson.encode({"d": Decimal128("-1.50")})
    let expected = b"\x18\0\0\0\x13d\0\x96\0\0\0\0\0\0\0\0\0\0\0\0\0\x3c\xb0\0";
    let doc = doc! { "d": BsonDecimal(dec!(-1.50 as Bid128)) };
    assert_eq!(doc.to_vec().unwrap(), expected);
}

#[test]
fn match_the_bson_parser() {
    let digits = "9876543210123456789012345678901234";
    for exp in [
        -6176, -6175, -4000, -34, -7, -6, -1, 0, 1, 33, 5000, 6110, 6111,
    ] {
        for len in 0..=digits.len() {
            for sign in ["", "-"] {
                let coefficient = if len == 0 { "0" } else { &digits[..len] };
                let text = format!("{sign}{coefficient}E{exp}");
                let wire: Decimal128 = text.parse().unwrap();
                let value = Bid128::parse_quantum(&text).unwrap();
                assert_eq!(Decimal128::from(BsonDecimal(value)), wire, "{text}");
                assert_eq!(BsonDecimal::from(wire).0.to_string(), wire.to_string());
            }
        }
    }
}

#[test]
fn copy_every_bit() {
    let patterns = [
        // Coefficients above 34 digits read as zero.
        0x3041ed09bead87c0378d8e6400000000,
        0x6c09ed09bead87c0378d8e6400000000,
        // Diagnostics, including one too large to be canonical.
        0x7c00000000000000000000000000007b,
        0xfe00314dc6448d9338c15b09ffffffff,
        0x7c003fffffffffffffffffffffffffff,
        // Ignored bits in infinities and NaNs.
        0x7bffffffffffffffffffffffffffffff,
        u128::MAX,
    ];
    let walking = (0..128).flat_map(|i| [1 << i, !(1 << i), (1 << i) - 1]);
    for bits in patterns.into_iter().chain(walking) {
        let wire = Decimal128::from_bytes(bits.to_le_bytes());
        let value = BsonDecimal::from(wire);
        assert_eq!(value.0.to_bits(), bits);
        assert_eq!(Decimal128::from(value), wire);
    }
    assert!(Bid128::from_bits(patterns[0]).is_zero());
    assert!(Bid128::from_bits(patterns[1]).is_zero());
    assert_eq!(Bid128::from_bits(patterns[2]).payload(), Some(123));
}

#[test]
fn convert_other_types_exactly() {
    let price = Fixed64::<2>::from_raw(-150);
    let word = Bid128::try_from_exact(&price).unwrap();
    assert_eq!(word.to_bits(), 0xb03c0000000000000000000000000096);
    assert_eq!(Fixed64::<2>::try_from_exact(&word), Ok(price));
    assert_eq!(
        Fixed64::<0>::try_from_exact(&word),
        Err(ConversionError::Inexact)
    );
    assert_eq!(
        Fixed64::<0>::try_from_rounded(&word, Rounding::HalfEven)
            .unwrap()
            .raw(),
        -2
    );

    let zero = Fixed64::<2>::try_from_exact(&dec!(-0.00 as Bid128)).unwrap();
    assert_eq!(
        Bid128::try_from_exact(&zero).unwrap().to_bits(),
        0x303c0000000000000000000000000000
    );

    // An IEEE encoding change keeps the diagnostic.
    let nan: Dpd128 = "-sNaN123".parse().unwrap();
    let word = Bid128::try_from_exact(&nan).unwrap();
    assert_eq!(word.to_bits(), 0xfe00000000000000000000000000007b);
    assert_eq!(
        Fixed64::<2>::try_from_exact(&word),
        Err(ConversionError::NonFinite)
    );

    // 35 significant digits have no Decimal128 value. Trailing zeros do.
    let wide: Scaled256 = "12345678901234567890123456789012345".parse().unwrap();
    assert_eq!(Bid128::try_from_exact(&wide), Err(ConversionError::Inexact));
    let zeros: Fixed256<0> = "12345678901234567890123456789012340".parse().unwrap();
    assert_eq!(
        Bid128::try_from_exact(&zeros).unwrap().to_string(),
        "1.234567890123456789012345678901234E+34"
    );
}
