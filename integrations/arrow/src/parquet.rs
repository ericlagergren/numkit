//! Nullable Parquet DECIMAL payloads carried in Arrow binary arrays.

use arrow_array::{
    Array, GenericBinaryArray, LargeBinaryArray, OffsetSizeTrait, PrimitiveArray,
    builder::{LargeBinaryBuilder, PrimitiveBuilder},
    types::DecimalType,
};
use num_traits::{FromBytes, ToBytes};
use numkit::{ArrowDecimal, ConversionError, ParquetDecimal, ParquetStorage};

use super::{Error, codec};

/// Validate both schemas before allocating output, including empty
/// and all-null inputs. The Parquet scale must be nonnegative.
fn codecs<D: DecimalType>(
    storage: ParquetStorage,
    precision: u8,
    scale: i8,
) -> Result<(ArrowDecimal, ParquetDecimal), Error> {
    let arrow = codec::<D>(precision, scale)?;
    let parquet = u8::try_from(scale)
        .map_err(|_| ConversionError::Invalid)
        .and_then(|s| ParquetDecimal::new(storage, precision, s))
        .map_err(|source| Error {
            data_type: D::TYPE_CONSTRUCTOR(precision, scale),
            row: None,
            source,
        })?;
    Ok((arrow, parquet))
}

/// Convert an Arrow decimal array or slice to nullable Parquet DECIMAL
/// payloads. Each present cell contains a single PLAIN value without a
/// length prefix. Integers are little-endian. Byte arrays are signed
/// big-endian, using minimal width for [`ParquetStorage::Bytes`].
///
/// Keep the input precision, scale and chosen storage alongside the
/// returned array for [`decode_parquet_payloads`]. The Arrow validity
/// bitmap records nulls. Page encoding and file metadata are separate.
///
/// ```
/// use arrow_array::{Array, Decimal64Array, types::Decimal64Type};
/// use numkit::ParquetStorage;
/// use numkit_arrow::{decode_parquet_payloads, encode_parquet_payloads};
///
/// let x = Decimal64Array::from(vec![Some(-129), None]).with_precision_and_scale(6, 2)?;
/// let storage = ParquetStorage::Fixed(3);
/// let cells = encode_parquet_payloads(&x, storage)?;
/// assert_eq!(cells.value(0), &[0xff, 0xff, 0x7f]);
/// assert!(cells.is_null(1));
/// let y = decode_parquet_payloads::<Decimal64Type>(&cells, storage, 6, 2)?;
/// assert_eq!(y, x);
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
///
/// # Errors
///
/// Rejects invalid decimal metadata, negative scales and insufficient
/// physical width. Reports the first out-of-precision coefficient at
/// its zero-based row relative to the slice. Null payloads are ignored.
pub fn encode_parquet_payloads<D: DecimalType<Native: ToBytes>>(
    array: &PrimitiveArray<D>,
    storage: ParquetStorage,
) -> Result<LargeBinaryArray, Error> {
    let (precision, scale) = (array.precision(), array.scale());
    let (arrow, parquet) = codecs::<D>(storage, precision, scale)?;
    let mut out = LargeBinaryBuilder::with_capacity(array.len(), 0);
    let mut scratch = [0; 32];
    for (row, value) in array.iter().enumerate() {
        let Some(value) = value else {
            out.append_null();
            continue;
        };
        let failure = |source| Error {
            data_type: D::TYPE_CONSTRUCTOR(precision, scale),
            row: Some(row),
            source,
        };
        let x = arrow.read(value.to_le_bytes().as_ref()).map_err(failure)?;
        out.append_value(parquet.write(&x, &mut scratch).map_err(failure)?);
    }
    Ok(out.finish())
}

/// Convert nullable Parquet DECIMAL payloads to an Arrow decimal array
/// at the supplied precision and scale. Both `BinaryArray` and
/// `LargeBinaryArray` slices are accepted. Each present value contains
/// the scalar bytes described by [`encode_parquet_payloads`].
///
/// # Errors
///
/// Rejects invalid metadata, including negative scale, or a precision
/// too large for the Parquet storage or target Arrow type. Reports the
/// first non-null cell with invalid length or out-of-range coefficient
/// relative to the supplied slice. No partial output escapes.
pub fn decode_parquet_payloads<D: DecimalType<Native: FromBytes<Bytes: Default + Sized>>>(
    payloads: &GenericBinaryArray<impl OffsetSizeTrait>,
    storage: ParquetStorage,
    precision: u8,
    scale: i8,
) -> Result<PrimitiveArray<D>, Error> {
    let (arrow, parquet) = codecs::<D>(storage, precision, scale)?;
    let mut out = PrimitiveBuilder::<D>::with_capacity(payloads.len())
        .with_data_type(D::TYPE_CONSTRUCTOR(precision, scale));
    for (row, bytes) in payloads.iter().enumerate() {
        let Some(bytes) = bytes else {
            out.append_null();
            continue;
        };
        let failure = |source| Error {
            data_type: D::TYPE_CONSTRUCTOR(precision, scale),
            row: Some(row),
            source,
        };
        let x = parquet.read(bytes).map_err(failure)?;
        let mut buffer = <D::Native as FromBytes>::Bytes::default();
        arrow.write(&x, buffer.as_mut()).map_err(failure)?;
        out.append_value(D::Native::from_le_bytes(&buffer));
    }
    Ok(out.finish())
}
