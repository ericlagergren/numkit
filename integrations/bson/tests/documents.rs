//! Typed fields inside BSON documents and Extended JSON.
#![cfg(feature = "serde")]

use bson::{
    Bson, Decimal128, deserialize_from_bson, deserialize_from_slice, doc, serialize_to_vec,
};
use numkit::{Bid128, dec};
use numkit_bson::BsonDecimal;
use serde::{Deserialize, Serialize};

#[derive(Debug, PartialEq, Deserialize, Serialize)]
struct Trade {
    price: BsonDecimal,
    fee: Option<BsonDecimal>,
    fills: Vec<BsonDecimal>,
}

#[derive(Deserialize, Serialize)]
struct Single {
    d: BsonDecimal,
}

/// A document with the single field d, hand assembled from the BSON grammar.
fn document(bits: u128) -> Vec<u8> {
    let mut bytes = b"\x18\0\0\0\x13d\0".to_vec();
    bytes.extend(bits.to_le_bytes());
    bytes.push(0);
    bytes
}

#[test]
fn write_native_fields() {
    let trade = Trade {
        price: BsonDecimal(dec!(1.50 as Bid128)),
        fee: None,
        fills: vec![
            BsonDecimal(dec!(-0.00 as Bid128)),
            BsonDecimal(Bid128::INFINITY),
        ],
    };
    let bytes = serialize_to_vec(&trade).unwrap();
    let expected = doc! {
        "price": "1.50".parse::<Decimal128>().unwrap(),
        "fee": null,
        "fills": ["-0.00".parse::<Decimal128>().unwrap(), "Infinity".parse::<Decimal128>().unwrap()],
    };
    assert_eq!(bytes, expected.to_vec().unwrap());
    let back: Trade = deserialize_from_slice(&bytes).unwrap();
    assert_eq!(back, trade);
    assert_eq!(back.fills[0].0.to_bits(), trade.fills[0].0.to_bits());
    let back: Trade = deserialize_from_bson(expected.into()).unwrap();
    assert_eq!(back, trade);
}

#[test]
fn preserve_raw_words() {
    for bits in [
        0x3041ed09bead87c0378d8e6400000000,
        0xfe00000000000000000000000000007b,
        0x7bffffffffffffffffffffffffffffff,
        u128::MAX,
    ] {
        let bytes = document(bits);
        let value: Single = deserialize_from_slice(&bytes).unwrap();
        assert_eq!(value.d.0.to_bits(), bits);
        assert_eq!(serialize_to_vec(&value).unwrap(), bytes);
    }
}

#[test]
fn reject_other_types_and_truncation() {
    for other in [
        Bson::Double(1.5),
        Bson::Int32(1),
        Bson::Int64(1),
        Bson::String("1.5".into()),
        Bson::Null,
        // This is what numkit's own Serde implementation writes.
        Bson::Binary(bson::Binary {
            subtype: bson::spec::BinarySubtype::Generic,
            bytes: Bid128::ONE.to_be_bytes().to_vec(),
        }),
    ] {
        let bytes = doc! { "d": other }.to_vec().unwrap();
        assert!(deserialize_from_slice::<Single>(&bytes).is_err());
    }
    let bytes = document(Bid128::ONE.to_bits());
    for len in 0..bytes.len() {
        assert!(deserialize_from_slice::<Single>(&bytes[..len]).is_err());
        // The same with a length prefix that matches the shorter input.
        let mut short = bytes[..len].to_vec();
        if let Some(prefix) = short.get_mut(..4) {
            prefix.copy_from_slice(&(len as i32).to_le_bytes());
            assert!(deserialize_from_slice::<Single>(&short).is_err());
        }
    }
}

#[test]
fn extended_json_loses_nan_details() {
    let write = |bits| serde_json::to_string(&BsonDecimal(Bid128::from_bits(bits))).unwrap();
    let read = |text: &str| serde_json::from_str::<BsonDecimal>(text);
    let price = r#"{"$numberDecimal":"-1.50"}"#;
    assert_eq!(write(0xb03c0000000000000000000000000096), price);
    assert_eq!(
        read(price).unwrap().0.to_bits(),
        0xb03c0000000000000000000000000096
    );
    assert_eq!(
        write(0xfe00000000000000000000000000007b),
        r#"{"$numberDecimal":"NaN"}"#
    );
    // 35 digits would need rounding.
    assert!(read(r#"{"$numberDecimal":"12345678901234567890123456789012345"}"#).is_err());
}
