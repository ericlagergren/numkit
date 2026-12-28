//! Records written and read by apache-avro.
#![allow(
    clippy::panic,
    clippy::unwrap_used,
    reason = "a failure here should fail the test"
)]

use apache_avro::{
    Reader, Schema, Writer, reader::datum::GenericDatumReader, types::Value,
    writer::datum::GenericDatumWriter,
};
use numkit::{ConversionError, Decimal, Fixed64, Rounding};
use numkit_avro::AvroDecimal;
use serde::{Deserialize, Serialize};

const TRADE: &str = r#"{
    "type": "record", "name": "Trade", "fields": [
        {"name": "price", "type":
            {"type": "bytes", "logicalType": "decimal", "precision": 9, "scale": 2}},
        {"name": "rate", "type":
            {"type": "fixed", "name": "Rate", "size": 8,
             "logicalType": "decimal", "precision": 18, "scale": 6}},
        {"name": "fee", "type": ["null",
            {"type": "bytes", "logicalType": "decimal", "precision": 9, "scale": 2}]},
        {"name": "tip", "type": ["null",
            {"type": "bytes", "logicalType": "decimal", "precision": 9, "scale": 2}]}
    ]}"#;

/// The same record written by fastavro 1.14.0 with `schemaless_writer`:
/// price −123.45, rate 0.5, no fee and tip 2.50.
const FASTAVRO: &[u8] = b"\x04\xcf\xc7\0\0\0\0\0\x07\xa1\x20\0\x02\x04\0\xfa";

/// Columns of the price and rate fields.
fn columns(schema: &Schema) -> [AvroDecimal; 2] {
    let Schema::Record(record) = schema else {
        panic!("not a record")
    };
    [0, 1].map(|i| AvroDecimal::from_schema(&record.fields[i].schema).unwrap())
}

fn trade(schema: &Schema) -> Value {
    let [money, rate] = columns(schema);
    let field =
        |x: AvroDecimal, n, scale| Value::Decimal(x.to_avro(&Decimal::new(n, scale)).unwrap());
    Value::Record(vec![
        ("price".into(), field(money, -12345, 2)),
        ("rate".into(), field(rate, 5, 1)),
        ("fee".into(), Value::Union(0, Box::new(Value::Null))),
        ("tip".into(), Value::Union(1, Box::new(field(money, 25, 1)))),
    ])
}

fn check(schema: &Schema, value: Value) {
    let [money, rate] = columns(schema);
    let Value::Record(fields) = value else {
        panic!("not a record")
    };
    let [
        (_, Value::Decimal(price)),
        (_, Value::Decimal(r)),
        (_, fee),
        (_, tip),
    ] = &fields[..]
    else {
        panic!("unexpected fields {fields:?}")
    };
    assert_eq!(money.from_avro::<Fixed64<2>>(price).unwrap().raw(), -12345);
    assert_eq!(rate.from_avro::<Fixed64<6>>(r).unwrap().raw(), 500_000);
    assert_eq!(fee, &Value::Union(0, Box::new(Value::Null)));
    let Value::Union(1, tip) = tip else {
        panic!("missing tip")
    };
    let Value::Decimal(tip) = &**tip else {
        panic!("not a decimal")
    };
    assert_eq!(money.from_avro::<Decimal>(tip).unwrap().to_string(), "2.50");
}

#[test]
fn match_a_fastavro_record() {
    let schema = Schema::parse_str(TRADE).unwrap();
    let writer = GenericDatumWriter::builder(&schema).build().unwrap();
    assert_eq!(writer.write_value_to_vec(trade(&schema)).unwrap(), FASTAVRO);
    let reader = GenericDatumReader::builder(&schema).build().unwrap();
    check(&schema, reader.read_value(&mut &FASTAVRO[..]).unwrap());
    for len in 0..FASTAVRO.len() {
        assert!(reader.read_value(&mut &FASTAVRO[..len]).is_err());
    }
}

#[test]
fn read_an_object_container() {
    let schema = Schema::parse_str(TRADE).unwrap();
    let mut writer = Writer::new(&schema, Vec::new()).unwrap();
    for _ in 0..3 {
        writer.append_value(trade(&schema)).unwrap();
    }
    let file = writer.into_inner().unwrap();
    let reader = Reader::new(&file[..]).unwrap();
    // Read the declaration from the file.
    let schema = reader.writer_schema().clone();
    let mut rows = 0;
    for value in reader {
        check(&schema, value.unwrap());
        rows += 1;
    }
    assert_eq!(rows, 3);
}

#[derive(Debug, PartialEq, Deserialize, Serialize)]
struct Trade {
    price: apache_avro::Decimal,
    rate: apache_avro::Decimal,
    fee: Option<apache_avro::Decimal>,
    tip: Option<apache_avro::Decimal>,
}

#[test]
fn fill_a_typed_record() {
    let schema = Schema::parse_str(TRADE).unwrap();
    let [money, rate] = columns(&schema);
    let row = Trade {
        price: money.to_avro(&Decimal::new(-12345, 2)).unwrap(),
        rate: rate.to_avro(&Decimal::new(5, 1)).unwrap(),
        fee: None,
        tip: Some(money.to_avro(&Decimal::new(25, 1)).unwrap()),
    };
    let writer = GenericDatumWriter::builder(&schema).build().unwrap();
    assert_eq!(writer.write_ser_to_vec(&row).unwrap(), FASTAVRO);
    let reader = GenericDatumReader::builder(&schema).build().unwrap();
    let back: Trade = reader.read_deser(&mut &FASTAVRO[..]).unwrap();
    assert_eq!(back, row);
    assert_eq!(
        rate.from_avro::<Fixed64<6>>(&back.rate).unwrap().raw(),
        500_000
    );
}

#[test]
fn check_digits_that_the_reader_ignores() {
    let schema = Schema::parse_str(
        r#"{"type": "bytes", "logicalType": "decimal", "precision": 4, "scale": 2}"#,
    )
    .unwrap();
    let column = AvroDecimal::from_schema(&schema).unwrap();
    let reader = GenericDatumReader::builder(&schema).build().unwrap();
    let read = |mut bytes: &[u8]| match reader.read_value(&mut bytes) {
        Ok(Value::Decimal(x)) => column.from_avro::<Decimal>(&x).ok(),
        _ => None,
    };
    assert_eq!(read(b"\x04\x27\x0f"), Some(Decimal::new(9999, 2)));
    assert_eq!(read(b"\x04\x27\x10"), None);
    // Empty, truncated, negative and enormous lengths.
    for bytes in [
        &b"\0"[..],
        b"\x04\x27",
        b"\x01\x27",
        b"\xfe\xff\xff\xff\xff\xff\xff\xff\xff\x01\x27",
    ] {
        assert_eq!(read(bytes), None);
    }
}

#[test]
fn resolve_between_storage_types() {
    let bytes = Schema::parse_str(
        r#"{"type": "bytes", "logicalType": "decimal", "precision": 4, "scale": 2}"#,
    )
    .unwrap();
    let column = AvroDecimal::fixed(8, 4, 2).unwrap();
    // The reader keeps the writer's width.
    let reader = GenericDatumReader::builder(&bytes).build().unwrap();
    let Value::Decimal(x) = reader.read_value(&mut &b"\x02\x83"[..]).unwrap() else {
        panic!("not a decimal")
    };
    assert_eq!(column.from_avro(&x), Ok(Decimal::new(-125, 2)));
}

#[test]
fn check_schemas() {
    let parse = |text| AvroDecimal::from_schema(&Schema::parse_str(text).unwrap());
    let bytes = r#"{"type": "bytes", "logicalType": "decimal", "precision": 4}"#;
    assert_eq!(parse(bytes), AvroDecimal::bytes(4, 0));
    let fixed = r#"{"type": "fixed", "name": "f", "size": 16,
        "logicalType": "decimal", "precision": 38, "scale": 38}"#;
    assert_eq!(parse(fixed), AvroDecimal::fixed(16, 38, 38));
    for text in [
        r#""bytes""#,
        r#"{"type": "bytes", "logicalType": "big-decimal"}"#,
        // The parser ignores the logical type of the next three.
        r#"{"type": "bytes", "logicalType": "decimal", "precision": 0}"#,
        r#"{"type": "bytes", "logicalType": "decimal", "precision": 2, "scale": 3}"#,
        r#"{"type": "bytes", "logicalType": "decimal", "precision": 2, "scale": -1}"#,
        // It accepts this one, although two bytes hold only four digits.
        r#"{"type": "fixed", "name": "f", "size": 2, "logicalType": "decimal", "precision": 5}"#,
    ] {
        assert_eq!(parse(text), Err(ConversionError::Invalid), "{text}");
    }
    let column = parse(bytes).unwrap().with_rounding(Rounding::Up);
    assert_eq!(column.write(&Decimal::new(11, 1)), Ok(vec![2]));
}
