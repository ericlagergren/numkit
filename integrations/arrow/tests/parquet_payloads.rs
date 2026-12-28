//! Arrow decimal to physical Parquet payload conversion, including sliced arrays.
use arrow_array::{
    Array, BinaryArray, Decimal32Array, Decimal64Array, Decimal128Array, LargeBinaryArray,
    types::{Decimal32Type, Decimal64Type, Decimal128Type, Decimal256Type},
};
use arrow_buffer::NullBuffer;
use arrow_schema::DataType;
use numkit::{ConversionError, ParquetStorage};
use numkit_arrow::{Error, decode_parquet_payloads, encode_parquet_payloads};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn bytes_are_signed_and_follow_parquet_byte_order() -> Test {
    let x = Decimal32Array::from(vec![
        Some(77),
        None,
        Some(-129),
        Some(-128),
        Some(0),
        Some(128),
        None,
    ])
    .with_precision_and_scale(5, 2)?;
    let cells = encode_parquet_payloads(&x, ParquetStorage::Bytes)?;
    assert_eq!(cells.value(2), &[0xff, 0x7f]);
    assert_eq!(cells.value(3), &[0x80]);
    assert_eq!(cells.value(4), &[0]);
    assert_eq!(cells.value(5), &[0, 0x80]);
    assert_eq!(
        encode_parquet_payloads(&x, ParquetStorage::Int32)?.value(2),
        &(-129i32).to_le_bytes()
    );
    assert_eq!(
        encode_parquet_payloads(&x, ParquetStorage::Int64)?.value(2),
        &(-129i64).to_le_bytes()
    );
    assert_eq!(
        encode_parquet_payloads(&x, ParquetStorage::Fixed(3))?.value(2),
        &[0xff, 0xff, 0x7f]
    );

    for storage in [
        ParquetStorage::Int32,
        ParquetStorage::Int64,
        ParquetStorage::Fixed(3),
        ParquetStorage::Fixed(32),
        ParquetStorage::Bytes,
    ] {
        let bytes = encode_parquet_payloads(&x, storage)?;
        let slice = bytes.slice(1, 6);
        assert_eq!(slice, encode_parquet_payloads(&x.slice(1, 6), storage)?);
        let same = decode_parquet_payloads::<Decimal32Type>(&slice, storage, 5, 2)?;
        assert_eq!(same, x.slice(1, 6));
        // The target may use a wider Arrow coefficient.
        let wide = decode_parquet_payloads::<Decimal128Type>(&slice, storage, 5, 2)?;
        assert_eq!(wide.data_type(), &DataType::Decimal128(5, 2));
        assert_eq!(
            wide.iter().collect::<Vec<_>>(),
            [None, Some(-129), Some(-128), Some(0), Some(128), None]
        );
    }
    Ok(())
}

#[test]
fn small_offsets_and_redundant_sign_bytes() -> Test {
    let values = BinaryArray::from(vec![
        Some(&[0x10][..]),
        None,
        Some(&[0xff, 0xff, 0x80]),
        Some(&[0, 0, 1]),
        None,
    ]);
    let column =
        decode_parquet_payloads::<Decimal64Type>(&values.slice(1, 4), ParquetStorage::Bytes, 8, 5)?;
    assert_eq!(
        column.iter().collect::<Vec<_>>(),
        [None, Some(-128), Some(1), None]
    );
    assert_eq!(column.data_type(), &DataType::Decimal64(8, 5));
    let canonical = encode_parquet_payloads(&column, ParquetStorage::Bytes)?;
    assert_eq!(canonical.value(1), &[0x80]);
    assert_eq!(canonical.value(2), &[1]);
    Ok(())
}

#[test]
fn metadata_precedes_allocation_and_row_checks() -> Test {
    for len in [0, 13] {
        let rows = Decimal128Array::from(vec![None::<i128>; len]);
        let empty = LargeBinaryArray::from_iter(std::iter::repeat_n(None::<&[u8]>, len));
        for (storage, precision, scale) in [
            (ParquetStorage::Bytes, 0, 0),
            (ParquetStorage::Bytes, 39, 0),
            (ParquetStorage::Bytes, 1, 2),
            (ParquetStorage::Int32, 9, -1),
            (ParquetStorage::Int64, 12, -128),
            (ParquetStorage::Int32, 10, 2),
            (ParquetStorage::Int64, 19, 2),
            (ParquetStorage::Fixed(2), 5, 2),
            (ParquetStorage::Fixed(0), 1, 0),
            (ParquetStorage::Fixed(33), 38, 0),
        ] {
            let data_type = DataType::Decimal128(precision, scale);
            let invalid = rows.clone().with_data_type(data_type.clone());
            let error = Error {
                data_type,
                row: None,
                source: ConversionError::Invalid,
            };
            assert_eq!(
                encode_parquet_payloads(&invalid, storage).unwrap_err(),
                error
            );
            assert_eq!(
                decode_parquet_payloads::<Decimal128Type>(&empty, storage, precision, scale)
                    .unwrap_err(),
                error
            );
        }
        assert_eq!(
            decode_parquet_payloads::<Decimal32Type>(&empty, ParquetStorage::Int64, 10, 2)
                .unwrap_err()
                .row,
            None
        );
        assert_eq!(
            decode_parquet_payloads::<Decimal256Type>(&empty, ParquetStorage::Bytes, 76, 76)?
                .null_count(),
            len
        );
    }
    Ok(())
}

#[test]
fn bad_payloads_under_nulls_and_relative_error_indices() -> Test {
    // At precision 3 the raw coefficient 1000 is out of range.
    let x = Decimal64Array::new(
        vec![0, 0, 1000, 123, 1000, 1001].into(),
        Some(NullBuffer::from(vec![true, true, false, true, true, true])),
    )
    .with_precision_and_scale(3, 0)?;
    let valid = encode_parquet_payloads(&x.slice(2, 2), ParquetStorage::Bytes)?;
    assert!(valid.is_null(0));
    assert_eq!(valid.value(1), &[123]);
    let error = Error {
        data_type: DataType::Decimal64(3, 0),
        row: Some(2),
        source: ConversionError::Range,
    };
    assert_eq!(
        encode_parquet_payloads(&x.slice(2, 4), ParquetStorage::Bytes).unwrap_err(),
        error
    );

    for (storage, valid, bad, source) in [
        (
            ParquetStorage::Bytes,
            vec![127],
            vec![],
            ConversionError::Invalid,
        ),
        (
            ParquetStorage::Bytes,
            vec![127],
            vec![0; 33],
            ConversionError::Invalid,
        ),
        (
            ParquetStorage::Bytes,
            vec![127],
            vec![3, 232],
            ConversionError::Range,
        ),
        (
            ParquetStorage::Fixed(2),
            vec![0, 127],
            vec![127],
            ConversionError::Invalid,
        ),
        (
            ParquetStorage::Int32,
            127i32.to_le_bytes().to_vec(),
            vec![0; 8],
            ConversionError::Invalid,
        ),
    ] {
        let payloads = BinaryArray::from(vec![
            Some(&bad[..]),
            Some(&bad),
            Some(&valid),
            Some(&bad),
            Some(&bad),
        ]);
        let nulls = NullBuffer::from(vec![true, false, true, true, true]);
        let (offsets, values, _) = payloads.into_parts();
        let cells = BinaryArray::new(offsets, values, Some(nulls));
        let result = decode_parquet_payloads::<Decimal64Type>(&cells.slice(1, 2), storage, 3, 0)?;
        assert_eq!(result.iter().collect::<Vec<_>>(), [None, Some(127)]);
        let failure = decode_parquet_payloads::<Decimal64Type>(&cells.slice(1, 4), storage, 3, 0)
            .unwrap_err();
        assert_eq!(
            failure,
            Error {
                source,
                ..error.clone()
            }
        );
    }
    Ok(())
}
