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
    builder::{ArrayBuilder, PrimitiveBuilder},
    types::{DecimalType, validate_decimal_precision_and_scale},
};
use arrow_schema::DataType;
use num_traits::{FromBytes, ToBytes};
use numkit::{ArrowDecimal, ByteOrder, ConversionError, Operand, Scaled256};
pub use parquet::{decode_parquet_payloads, encode_parquet_payloads};

/// Invalid metadata or a non-null row that could not be converted.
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
    rows: &[Option<impl Operand>],
    precision: u8,
    scale: i8,
) -> Result<PrimitiveArray<D>, Error> {
    let mut builder = DecimalBuilder::<D>::with_capacity(rows.len(), precision, scale)?;
    for row in rows {
        builder.append(row.as_ref())?;
    }
    Ok(builder.finish())
}

/// Incremental form of [`encode`] for checking output precision before
/// evaluating the next input row.
#[derive(Debug)]
pub struct DecimalBuilder<D: DecimalType> {
    codec: ArrowDecimal,
    data_type: DataType,
    builder: PrimitiveBuilder<D>,
}

impl<D: DecimalType<Native: FromBytes<Bytes: Default + Sized>>> DecimalBuilder<D> {
    /// Reserve space for `capacity` rows at the given precision and scale.
    ///
    /// # Errors
    ///
    /// Rejects invalid decimal metadata before allocating buffers.
    pub fn with_capacity(capacity: usize, precision: u8, scale: i8) -> Result<Self, Error> {
        let codec = codec::<D>(precision, scale)?;
        let data_type = D::TYPE_CONSTRUCTOR(precision, scale);
        let builder = PrimitiveBuilder::with_capacity(capacity).with_data_type(data_type.clone());
        Ok(Self {
            codec,
            data_type,
            builder,
        })
    }

    /// Append a value or null, rescaling exactly as in [`encode`].
    ///
    /// # Errors
    ///
    /// Non-finite values, inexact scale changes and precision overflow
    /// leave the builder unchanged. The error row counts prior appends.
    pub fn append(&mut self, row: Option<&impl Operand>) -> Result<(), Error> {
        if let Some(value) = row {
            let mut bytes = <D::Native as FromBytes>::Bytes::default();
            self.codec
                .write(value, bytes.as_mut())
                .map_err(|source| Error {
                    data_type: self.data_type.clone(),
                    row: Some(self.builder.len()),
                    source,
                })?;
            self.builder.append_value(D::Native::from_le_bytes(&bytes));
        } else {
            self.builder.append_null();
        }
        Ok(())
    }

    /// Return the array of successfully appended rows.
    pub fn finish(mut self) -> PrimitiveArray<D> {
        self.builder.finish()
    }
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
    let iter = decode_iter(array)?;
    let mut rows = Vec::with_capacity(iter.len());
    for row in iter {
        rows.push(row?);
    }
    Ok(rows)
}

/// Read an Arrow array or slice one row at a time, ignoring null payloads.
/// Each item is checked independently, so iteration can resume after a bad row.
///
/// # Errors
///
/// Rejects invalid metadata immediately, including for empty arrays. A
/// coefficient outside the declared precision produces an error item at
/// its zero-based row relative to the slice.
pub fn decode_iter<D: DecimalType<Native: ToBytes>>(
    array: &PrimitiveArray<D>,
) -> Result<impl ExactSizeIterator<Item = Result<Option<Scaled256>, Error>> + '_, Error> {
    let codec = codec::<D>(array.precision(), array.scale())?;
    Ok(array.iter().enumerate().map(move |(i, row)| {
        row.map(|n| codec.read(n.to_le_bytes().as_ref()))
            .transpose()
            .map_err(|source| Error {
                data_type: D::TYPE_CONSTRUCTOR(array.precision(), array.scale()),
                row: Some(i),
                source,
            })
    }))
}
