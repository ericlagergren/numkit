//! Exact conversion between nullable numkit decimals and Apache Arrow arrays.
//!
//! [`encode_parquet_payloads`] and [`decode_parquet_payloads`] convert
//! individual Parquet DECIMAL cells with Arrow validity and offsets.
//! A Parquet reader or writer handles file and page structure.
//!
//! Use Arrow's Decimal32Type, Decimal64Type, Decimal128Type or Decimal256Type
//! to select the coefficient width. A scale of -2 counts hundreds.
//!
//! ```
//! use arrow_array::types::Decimal64Type;
//! use numkit::Scaled256;
//! use numkit_arrow::{decode, encode};
//!
//! let rows = [Some(Scaled256::from_i128(-300, 0)), None];
//! let column = encode::<Decimal64Type>(&rows, 12, -2)?;
//! assert_eq!(column.value(0), -3);
//! let back = decode(&column)?;
//! assert_eq!(back, rows);
//! assert_eq!(back[0].unwrap().scale(), -2);
//! # Ok::<(), numkit_arrow::Error>(())
//! ```
mod parquet;

use core::fmt;

use arrow_array::{
    PrimitiveArray,
    builder::PrimitiveBuilder,
    types::{DecimalType, validate_decimal_precision_and_scale},
};
use arrow_schema::DataType;
use num_traits::{FromBytes, ToBytes};
use numkit::{ArrowDecimal, ByteOrder, ConversionError, DecimalOperand, Scaled256};
pub use parquet::{decode_parquet_payloads, encode_parquet_payloads};

/// Invalid metadata or the first non-null row that could not be converted.
#[derive(Clone, Debug, Eq, PartialEq)]
pub struct Error {
    /// Arrow width, precision and signed scale.
    pub data_type: DataType,
    /// Zero-based index relative to the input slice. Absent for invalid metadata.
    pub row: Option<usize>,
    /// Scalar conversion failure, or [`ConversionError::Invalid`] for metadata.
    pub source: ConversionError,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self.row {
            Some(i) => write!(f, "{} at row {i} of {}", self.source, self.data_type),
            None => write!(f, "invalid decimal metadata for {}", self.data_type),
        }
    }
}

impl core::error::Error for Error {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        Some(&self.source)
    }
}

// Arrow restricts positive scales more tightly than the scalar codec does.
// Validate even empty arrays, before allocating any output buffers.
fn codec<D: DecimalType>(precision: u8, scale: i8) -> Result<ArrowDecimal, Error> {
    validate_decimal_precision_and_scale::<D>(precision, scale)
        .map_err(|_| ConversionError::Invalid)
        .and_then(|()| {
            ArrowDecimal::new(
                D::BYTE_LENGTH as u8,
                precision,
                i32::from(scale),
                ByteOrder::Little,
            )
        })
        .map_err(|source| Error {
            data_type: D::TYPE_CONSTRUCTOR(precision, scale),
            row: None,
            source,
        })
}

/// Build an Arrow array, rescaling each value exactly to the declared scale.
/// Each `None` becomes a null. Signed zeros become coefficient zero.
///
/// # Errors
///
/// Rejects invalid Arrow metadata, non-finite values, inexact scale changes
/// and coefficients outside the declared precision. No partial array escapes.
pub fn encode<D: DecimalType<Native: FromBytes<Bytes: Default + Sized>>>(
    rows: &[Option<impl DecimalOperand>],
    precision: u8,
    scale: i8,
) -> Result<PrimitiveArray<D>, Error> {
    let codec = codec::<D>(precision, scale)?;
    let mut builder = PrimitiveBuilder::<D>::with_capacity(rows.len())
        .with_data_type(D::TYPE_CONSTRUCTOR(precision, scale));
    for (i, row) in rows.iter().enumerate() {
        if let Some(value) = row {
            let mut bytes = <D::Native as FromBytes>::Bytes::default();
            codec.write(value, bytes.as_mut()).map_err(|source| Error {
                data_type: D::TYPE_CONSTRUCTOR(precision, scale),
                row: Some(i),
                source,
            })?;
            builder.append_value(D::Native::from_le_bytes(&bytes));
        } else {
            builder.append_null();
        }
    }
    Ok(builder.finish())
}

/// Read an Arrow array or slice at its declared scale. Null payloads are ignored.
///
/// # Errors
///
/// Rejects invalid metadata and non-null coefficients outside the declared
/// precision, even for input arrays built without Arrow's precision checks.
pub fn decode<D: DecimalType<Native: ToBytes>>(
    array: &PrimitiveArray<D>,
) -> Result<Vec<Option<Scaled256>>, Error> {
    let codec = codec::<D>(array.precision(), array.scale())?;
    let mut rows = Vec::with_capacity(array.len());
    for (i, row) in array.iter().enumerate() {
        let value = row
            .map(|n| codec.read(n.to_le_bytes().as_ref()))
            .transpose()
            .map_err(|source| Error {
                data_type: D::TYPE_CONSTRUCTOR(array.precision(), array.scale()),
                row: Some(i),
                source,
            })?;
        rows.push(value);
    }
    Ok(rows)
}
