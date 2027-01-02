//! Exercise complete arrays with upstream Arrow producers and consumers.
use std::sync::Arc;

use arrow_array::{
    Array, ArrayRef, Decimal32Array, PrimitiveArray, RecordBatch,
    types::{Decimal32Type, Decimal64Type, Decimal128Type, Decimal256Type},
};
use arrow_buffer::{NullBuffer, i256};
use arrow_schema::DataType;
use numkit::{ArrowDecimal, Bid64, ByteOrder, ConversionError, Fixed64, Scaled256};
use numkit_arrow::{DecimalBuilder, Error, decode, decode_iter, encode};

macro_rules! round_trip {
    ($name:ident, $ty:ty, $native:ty, $p:literal, $schema:ident) => {
        #[test]
        fn $name() -> Result<(), Box<dyn std::error::Error>> {
            let nines = "9".repeat($p);
            let high = nines.parse::<Scaled256>()?;
            let low = format!("-{nines}").parse::<Scaled256>()?;
            let overflow = format!("1{}", "0".repeat($p));

            for scale in [i8::MIN, -2, 0, 2, $p] {
                let schema = DataType::$schema($p, scale);
                let value = |x: Scaled256| Scaled256::new(x.raw(), i32::from(scale));
                let rows = (0..41)
                    .map(|i| match i % 5 {
                        0 => Some(value(high)),
                        2 => Some(value(low)),
                        3 => Some(Scaled256::from_i128(0, 0)),
                        _ => None,
                    })
                    .collect::<Vec<_>>();
                let column = encode::<$ty>(&rows, $p, scale)?;
                column.validate_decimal_precision($p)?;
                assert_eq!(column.value(0), nines.parse::<$native>()?);
                assert_eq!(column.value(2), format!("-{nines}").parse::<$native>()?);
                let batch = RecordBatch::try_from_iter([("amount", Arc::new(column) as ArrayRef)])?;
                assert_eq!(batch.schema().field(0).data_type(), &schema);
                assert!(batch.schema().field(0).is_nullable());

                // Start off a byte boundary and cross several validity bytes.
                let batch = batch.slice(3, 29);
                let slice = batch
                    .column(0)
                    .as_any()
                    .downcast_ref::<PrimitiveArray<$ty>>()
                    .ok_or("unexpected physical type")?;
                let expected = &rows[3..32];
                let decoded = decode(slice)?;
                assert_eq!(decoded, expected);
                assert_eq!(
                    slice.null_count(),
                    expected.iter().filter(|r| r.is_none()).count()
                );
                let codec = ArrowDecimal::new(
                    size_of::<$native>() as u8,
                    $p,
                    scale.into(),
                    ByteOrder::Little,
                )?;
                for (i, row) in expected.iter().enumerate() {
                    assert_eq!(slice.is_null(i), row.is_none());
                    if let Some(x) = row {
                        let mut buf = [0; size_of::<$native>()];
                        codec.write(x, &mut buf)?;
                        assert_eq!(buf, slice.value(i).to_le_bytes());
                        let scalar = codec.read(&buf)?;
                        assert_eq!(
                            decoded[i].map(|v| (v.raw(), v.scale())),
                            Some((scalar.raw(), scalar.scale()))
                        );
                    }
                }

                let too_large = value(overflow.parse()?);
                let error = Error {
                    data_type: schema,
                    row: Some(1),
                    source: ConversionError::Range,
                };
                assert_eq!(
                    encode::<$ty>(&[None, Some(too_large)], $p, scale).unwrap_err(),
                    error
                );
                for raw in [<$native>::MIN, overflow.parse::<$native>()?] {
                    // A null can hold bits that exceed the declared precision.
                    let external = PrimitiveArray::<$ty>::new(
                        vec![raw; 3].into(),
                        Some(NullBuffer::from(vec![true, false, true])),
                    )
                    .with_precision_and_scale($p, scale)?;
                    assert_eq!(decode(&external.slice(1, 1))?, [None]);
                    assert_eq!(decode(&external.slice(1, 2)).unwrap_err(), error);
                }
            }
            for len in [0, 33] {
                let rows = vec![None::<Scaled256>; len];
                let column = encode::<$ty>(&rows, 1, 0)?;
                assert_eq!(column.null_count(), len);
                assert_eq!(column.data_type(), &DataType::$schema(1, 0));
                assert_eq!(decode(&column)?, rows);

                for (p, s) in [(0, 0), ($p + 1, 0), (1, 2)] {
                    let data_type = DataType::$schema(p, s);
                    let external = column.clone().with_data_type(data_type.clone());
                    let error = Error {
                        data_type,
                        row: None,
                        source: ConversionError::Invalid,
                    };
                    assert_eq!(encode::<$ty>(&rows, p, s).unwrap_err(), error);
                    assert_eq!(decode(&external).unwrap_err(), error);
                }
            }
            Ok(())
        }
    };
}

round_trip!(decimal32, Decimal32Type, i32, 9, Decimal32);
round_trip!(decimal64, Decimal64Type, i64, 18, Decimal64);
round_trip!(decimal128, Decimal128Type, i128, 38, Decimal128);
round_trip!(decimal256, Decimal256Type, i256, 76, Decimal256);

#[test]
fn rescale_is_exact_and_reports_first_error() -> Result<(), Error> {
    let amount = |n| Some(Fixed64::<2>::from_raw(n));
    let rows = [amount(-12_300), None, amount(125), amount(10_000_000)];
    let column: Decimal32Array = encode(&rows[..2], 5, 0)?;
    assert_eq!(column.value(0), -123);
    assert_eq!(
        encode::<Decimal32Type>(&rows[..2], 6, 3)?.value(0),
        -123_000
    );
    assert_eq!(
        encode::<Decimal32Type>(&[amount(10_000)], 2, -2)?.value(0),
        1
    );
    for scale in [-1, 0, 1] {
        let error = encode::<Decimal32Type>(&rows[1..], 5, scale).unwrap_err();
        assert_eq!(
            error,
            Error {
                data_type: DataType::Decimal32(5, scale),
                row: Some(1),
                source: ConversionError::Inexact
            }
        );
    }
    Ok(())
}

#[test]
fn special_values_do_not_create_nulls() -> Result<(), Error> {
    let rows = [
        Some(-Bid64::ZERO),
        None,
        Some(Bid64::INFINITY),
        Some(Bid64::NAN),
    ];
    let column = encode::<Decimal32Type>(&rows[..2], 5, 2)?;
    assert_eq!(column.iter().collect::<Vec<_>>(), [Some(0), None]);
    for offset in [0, 3] {
        let error = encode::<Decimal32Type>(&rows[offset..], 5, 2).unwrap_err();
        assert_eq!(error.source, ConversionError::NonFinite);
        assert_eq!(error.row, Some(if offset == 0 { 2 } else { 0 }));
    }
    Ok(())
}

#[test]
fn incremental_rows_check_metadata_and_allow_recovery() -> Result<(), Box<dyn std::error::Error>> {
    let invalid = Decimal32Array::from(Vec::<i32>::new()).with_data_type(DataType::Decimal32(1, 2));
    assert!(decode_iter(&invalid).is_err());
    assert!(DecimalBuilder::<Decimal32Type>::with_capacity(0, 1, 2).is_err());

    let input = Decimal32Array::from(vec![Some(100), None, Some(-100), Some(99)])
        .with_precision_and_scale(2, -1)?
        .slice(1, 3);
    let mut rows = decode_iter(&input)?;
    assert_eq!(rows.len(), 3);
    assert_eq!(rows.next(), Some(Ok(None)));
    let error = Error {
        data_type: DataType::Decimal32(2, -1),
        row: Some(1),
        source: ConversionError::Range,
    };
    assert_eq!(rows.next(), Some(Err(error.clone())));
    let last = Scaled256::from_i128(99, -1);
    assert_eq!(rows.next(), Some(Ok(Some(last))));
    assert_eq!(rows.next(), None);

    let mut output = DecimalBuilder::<Decimal32Type>::with_capacity(2, 2, -1)?;
    output.append(None::<&Scaled256>)?;
    assert_eq!(
        output.append(Some(&Scaled256::from_i128(-100, -1))),
        Err(error)
    );
    output.append(Some(&last))?;
    let array = output.finish();
    assert_eq!(array.data_type(), &DataType::Decimal32(2, -1));
    assert_eq!(array.iter().collect::<Vec<_>>(), [None, Some(99)]);
    Ok(())
}
