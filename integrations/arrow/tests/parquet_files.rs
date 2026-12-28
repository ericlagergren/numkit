//! Interoperability with independently encoded and decoded Apache Parquet files.
use std::sync::Arc;

use arrow_array::{
    Array, ArrayRef, LargeBinaryArray, PrimitiveArray, RecordBatch,
    types::{Decimal32Type, Decimal64Type, Decimal128Type, Decimal256Type, DecimalType},
};
use bytes::Bytes;
use num_traits::{FromBytes, ToBytes};
use numkit::{ParquetStorage, Scaled256};
use numkit_arrow::{decode, decode_parquet_payloads, encode, encode_parquet_payloads};
use parquet::{
    arrow::{ArrowWriter, arrow_reader::ParquetRecordBatchReaderBuilder},
    basic::{Encoding, LogicalType, Type},
    column::reader::ColumnReader,
    data_type::{ByteArray, ByteArrayType, FixedLenByteArray},
    file::{
        properties::WriterProperties,
        reader::{FileReader, SerializedFileReader},
        writer::SerializedFileWriter,
    },
    schema::parser::parse_message_type,
};

type Test = Result<(), Box<dyn std::error::Error>>;

// Read the physical column and definition levels without Arrow schema hints.
// This checks the adapter bytes against the upstream writer independently
// of how the adapter reconstructs decimal arrays.
fn verify_physical(file: Bytes, cells: &LargeBinaryArray) -> Test {
    let reader = SerializedFileReader::new(file)?;
    assert_eq!(reader.num_row_groups(), cells.len().div_ceil(7));
    let mut offset = 0;
    for group in 0..reader.num_row_groups() {
        let batch = reader.get_row_group(group)?;
        let n = usize::try_from(batch.metadata().num_rows())?;
        let expected = cells.slice(offset, n);
        let mut levels = Vec::new();
        macro_rules! read {
            ($reader:expr, $convert:expr) => {{
                let mut values = Vec::new();
                let counts = $reader.read_records(n, Some(&mut levels), None, &mut values)?;
                assert_eq!(counts, (n, n - expected.null_count(), n));
                let payloads: Vec<Vec<u8>> = values.into_iter().map($convert).collect();
                payloads
            }};
        }
        let payloads = match batch.get_column_reader(0)? {
            ColumnReader::Int32ColumnReader(mut r) => read!(r, |x: i32| x.to_le_bytes().to_vec()),
            ColumnReader::Int64ColumnReader(mut r) => read!(r, |x: i64| x.to_le_bytes().to_vec()),
            ColumnReader::ByteArrayColumnReader(mut r) => {
                read!(r, |x: ByteArray| x.data().to_vec())
            }
            ColumnReader::FixedLenByteArrayColumnReader(mut r) => {
                read!(r, |x: FixedLenByteArray| x.data().to_vec())
            }
            _ => return Err("unexpected physical column".into()),
        };
        assert_eq!(
            levels,
            expected
                .iter()
                .map(|x| i16::from(x.is_some()))
                .collect::<Vec<_>>()
        );
        assert!(
            payloads
                .iter()
                .map(Vec::as_slice)
                .eq(expected.iter().flatten())
        );
        offset += n;
    }
    assert_eq!(offset, cells.len());
    Ok(())
}

fn round_trip<D: DecimalType>(
    rows: &[Option<Scaled256>],
    precision: u8,
    scale: i8,
    storage: ParquetStorage,
) -> Test
where
    D::Native: ToBytes + FromBytes<Bytes: Default + Sized>,
{
    let column = encode::<D>(rows, precision, scale)?;
    // Start the Arrow and validity slices off a byte boundary. The
    // first and last three input rows are deliberately outside the slice.
    let array = column.slice(3, rows.len() - 6);
    let expected = &rows[3..rows.len() - 3];
    let cells = encode_parquet_payloads(&array, storage)?;
    let reconstructed = decode_parquet_payloads::<D>(&cells, storage, precision, scale)?;
    assert_eq!(reconstructed, array);
    let batch = RecordBatch::try_from_iter([("amount", Arc::new(array) as ArrayRef)])?;
    let props = WriterProperties::builder()
        .set_encoding(Encoding::PLAIN)
        .set_dictionary_enabled(false)
        .set_max_row_group_row_count(Some(7))
        .build();
    let mut writer = ArrowWriter::try_new(Vec::new(), batch.schema(), Some(props))?;
    writer.write(&batch)?;
    let file = Bytes::from(writer.into_inner()?);
    verify_physical(file.clone(), &cells)?;

    let builder = ParquetRecordBatchReaderBuilder::try_new(file)?;
    let field = builder.parquet_schema().column(0);
    assert_eq!(field.type_precision(), i32::from(precision));
    assert_eq!(field.type_scale(), i32::from(scale));
    assert_eq!(
        field.logical_type_ref(),
        Some(&LogicalType::decimal(
            i32::from(scale),
            i32::from(precision)
        ))
    );
    let physical = match storage {
        ParquetStorage::Int32 => Type::INT32,
        ParquetStorage::Int64 => Type::INT64,
        ParquetStorage::Fixed(n) => {
            assert_eq!(field.type_length(), i32::from(n));
            Type::FIXED_LEN_BYTE_ARRAY
        }
        ParquetStorage::Bytes => return Err("ArrowWriter never chooses BYTE_ARRAY".into()),
    };
    assert_eq!(field.physical_type(), physical);
    assert_eq!(builder.schema().field(0).data_type(), column.data_type());

    let mut offset = 0;
    for batch in builder.with_batch_size(5).build()? {
        let batch = batch?;
        let part = batch
            .column(0)
            .as_any()
            .downcast_ref::<PrimitiveArray<D>>()
            .ok_or("changed Arrow decimal width")?;
        let count = part.len();
        assert_eq!(part.data_type(), column.data_type());
        assert_eq!(
            encode_parquet_payloads(part, storage)?,
            cells.slice(offset, count)
        );
        let values = decode(part)?;
        for (actual, original) in values.iter().zip(&expected[offset..offset + count]) {
            assert_eq!(
                actual.map(|x| (x.raw(), x.scale())),
                original.map(|x| (x.raw(), x.scale()))
            );
        }
        offset += count;
    }
    assert_eq!(offset, expected.len());
    Ok(())
}

fn cases<D: DecimalType>(precision: u8, storage: ParquetStorage) -> Test
where
    D::Native: ToBytes + FromBytes<Bytes: Default + Sized>,
{
    let nines = "9".repeat(precision.into());
    let high = nines.parse::<Scaled256>()?;
    let low = format!("-{nines}").parse::<Scaled256>()?;
    for scale in [0, 2, precision as i8] {
        let rows = (0..41)
            .map(|i| {
                let value = match i % 7 {
                    0 => high,
                    1 => low,
                    2 => Scaled256::from_i128(0, 0),
                    3 => Scaled256::from_i128(-129, 0),
                    4 => Scaled256::from_i128(128, 0),
                    _ => return None,
                };
                Some(Scaled256::new(value.raw(), i32::from(scale)))
            })
            .collect::<Vec<_>>();
        round_trip::<D>(&rows, precision, scale, storage)?;
    }
    for n in [6, 25] {
        round_trip::<D>(&vec![None; n], precision, 2, storage)?;
    }
    Ok(())
}

#[test]
fn arrow_writer_integer_columns() -> Test {
    cases::<Decimal32Type>(9, ParquetStorage::Int32)?;
    cases::<Decimal64Type>(18, ParquetStorage::Int64)?;
    // Physical type is selected from precision, independent of Arrow width.
    cases::<Decimal128Type>(9, ParquetStorage::Int32)?;
    cases::<Decimal256Type>(10, ParquetStorage::Int64)
}

#[test]
fn arrow_writer_fixed_width_columns() -> Test {
    cases::<Decimal128Type>(19, ParquetStorage::Fixed(9))?;
    cases::<Decimal128Type>(38, ParquetStorage::Fixed(16))?;
    cases::<Decimal256Type>(39, ParquetStorage::Fixed(17))?;
    cases::<Decimal256Type>(76, ParquetStorage::Fixed(32))
}

#[test]
fn variable_bytes_without_embedded_arrow_metadata() -> Test {
    // ArrowWriter chooses a fixed physical width. Supply BYTE_ARRAY
    // directly through the lower-level Parquet column writer.
    let schema =
        parse_message_type("message amounts { OPTIONAL BYTE_ARRAY amount (DECIMAL(76,4)); }")?;
    let large = "9".repeat(76).parse::<Scaled256>()?;
    let rows = (0..35)
        .map(|i| match i % 6 {
            0 => Some(Scaled256::new(large.raw(), 4)),
            1 => Some(Scaled256::from_i128(-129, 4)),
            2 => Some(Scaled256::from_i128(128, 4)),
            3 => Some(Scaled256::from_i128(0, 4)),
            _ => None,
        })
        .collect::<Vec<_>>();
    let column = encode::<Decimal256Type>(&rows, 76, 4)?;
    let cells = encode_parquet_payloads(&column, ParquetStorage::Bytes)?.slice(3, 29);
    let mut file = SerializedFileWriter::new(Vec::new(), Arc::new(schema), Default::default())?;
    for offset in (0..cells.len()).step_by(7) {
        let chunk = cells.slice(offset, (cells.len() - offset).min(7));
        let levels = chunk
            .iter()
            .map(|x| i16::from(x.is_some()))
            .collect::<Vec<_>>();
        let values = chunk
            .iter()
            .flatten()
            .map(ByteArray::from)
            .collect::<Vec<_>>();
        let mut group = file.next_row_group()?;
        let mut field = group.next_column()?.ok_or("missing field")?;
        let written = field
            .typed::<ByteArrayType>()
            .write_batch(&values, Some(&levels), None)?;
        assert_eq!(written, values.len());
        field.close()?;
        group.close()?;
    }
    let file = Bytes::from(file.into_inner()?);
    verify_physical(file.clone(), &cells)?;
    let mut offset = 0;
    for batch in ParquetRecordBatchReaderBuilder::try_new(file)?
        .with_batch_size(6)
        .build()?
    {
        let batch = batch?;
        let part = batch
            .column(0)
            .as_any()
            .downcast_ref::<PrimitiveArray<Decimal256Type>>()
            .ok_or("expected a Decimal256 column")?;
        assert_eq!(part, &column.slice(3 + offset, part.len()));
        assert_eq!(part.scale(), 4);
        offset += part.len();
    }
    assert_eq!(offset, cells.len());
    Ok(())
}
