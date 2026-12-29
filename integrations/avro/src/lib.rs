#![doc = include_str!("../README.md")]

use apache_avro::{
    Schema,
    schema::{DecimalSchema, InnerDecimalSchema},
};
use numkit::{BigInt, Context, ConversionError, Convert, Decimal, Operand, Rounding, Status};

/// The declared precision, scale and storage of an Avro decimal field.
///
/// ```
/// use numkit::Fixed64;
/// use numkit_avro::AvroDecimal;
///
/// let price = Fixed64::<2>::from_raw(-125);
/// let column = AvroDecimal::bytes(9, 2)?;
/// assert_eq!(column.write(&price)?, [0x83]);
/// let column = AvroDecimal::fixed(4, 9, 2)?;
/// assert_eq!(column.write(&price)?, [0xff, 0xff, 0xff, 0x83]);
/// assert_eq!(column.read::<Fixed64<2>>(&[0xff, 0xff, 0xff, 0x83])?, price);
/// # Ok::<(), numkit::ConversionError>(())
/// ```
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct AvroDecimal {
    precision: usize,
    scale: usize,
    /// Width of a fixed type, or None for bytes.
    size: Option<usize>,
    /// Policy for digits below the scale. None rejects them.
    rounding: Option<Rounding>,
}

impl AvroDecimal {
    /// Describe a decimal stored as `bytes`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] unless the precision is between
    /// 1 and [`Context::MAX_PRECISION`] and the scale is at most the precision.
    pub const fn bytes(precision: usize, scale: usize) -> Result<Self, ConversionError> {
        if precision == 0 || precision > Context::MAX_PRECISION || scale > precision {
            return Err(ConversionError::Invalid);
        }
        Ok(Self {
            precision,
            scale,
            size: None,
            rounding: None,
        })
    }

    /// Describe a decimal stored as `fixed` with a width in bytes.
    ///
    /// # Errors
    ///
    /// Also rejects a width that cannot hold every coefficient of the
    /// declared precision.
    pub const fn fixed(
        size: usize,
        precision: usize,
        scale: usize,
    ) -> Result<Self, ConversionError> {
        if precision > digits(size) {
            return Err(ConversionError::Invalid);
        }
        match Self::bytes(precision, scale) {
            Ok(x) => Ok(Self {
                size: Some(size),
                ..x
            }),
            Err(e) => Err(e),
        }
    }

    /// Take the declaration from a parsed schema.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for any schema other than a valid
    /// `decimal`. `apache-avro` ignores malformed decimal attributes while
    /// parsing, which leaves a plain `bytes` or `fixed` schema here.
    pub fn from_schema(schema: &Schema) -> Result<Self, ConversionError> {
        let Schema::Decimal(DecimalSchema {
            precision,
            scale,
            inner,
        }) = schema
        else {
            return Err(ConversionError::Invalid);
        };
        match inner {
            InnerDecimalSchema::Bytes => Self::bytes(precision.get(), *scale),
            InnerDecimalSchema::Fixed(x) => Self::fixed(x.size, precision.get(), *scale),
        }
    }

    /// Round digits below the scale when writing. Without this call, writing
    /// rejects them. Reading never rounds.
    ///
    /// ```
    /// use numkit::{ConversionError, Decimal, Rounding};
    /// use numkit_avro::AvroDecimal;
    ///
    /// let column = AvroDecimal::bytes(4, 2)?;
    /// let x = Decimal::new(1245, 3);
    /// assert_eq!(column.write(&x), Err(ConversionError::Inexact));
    /// let column = column.with_rounding(Rounding::HalfEven);
    /// assert_eq!(column.write(&x)?, [124]);
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub const fn with_rounding(self, mode: Rounding) -> Self {
        Self {
            rounding: Some(mode),
            ..self
        }
    }

    /// Write the unscaled integer in big-endian two's complement. A `bytes`
    /// field gets the fewest bytes that keep the sign. A `fixed` field is
    /// sign-extended. The Avro writer adds the length prefix of `bytes`.
    ///
    /// # Errors
    ///
    /// Rejects infinities, NaNs, coefficients with more digits than the
    /// precision and a `fixed` width that memory cannot hold. Returns
    /// [`ConversionError::Inexact`] for nonzero digits below the scale
    /// unless you chose a rounding mode.
    pub fn write(&self, value: &impl Operand) -> Result<Vec<u8>, ConversionError> {
        let value = value.as_decimal();
        if !value.is_finite() {
            return Err(ConversionError::NonFinite);
        }
        // Compare exponents before aligning a possibly distant value.
        if !value.is_zero() && value.adjusted() >= (self.precision - self.scale) as i64 {
            return Err(ConversionError::Range);
        }
        let mut cx = Context::new(self.precision)
            .map_err(|_| ConversionError::Invalid)?
            .with_rounding(self.rounding.unwrap_or(Rounding::Down));
        let x = cx.quantize(&value, self.scale as i64);
        if !x.is_finite() {
            return Err(ConversionError::Range);
        }
        if self.rounding.is_none() && cx.status().contains(Status::INEXACT) {
            return Err(ConversionError::Inexact);
        }
        let mut n = BigInt::from(x.coefficient());
        if x.is_sign_negative() {
            n = -n;
        }
        let bytes = n.to_signed_bytes_be();
        let Some(size) = self.size else {
            return Ok(bytes);
        };
        let padding = size
            .checked_sub(bytes.len())
            .ok_or(ConversionError::Range)?;
        let mut out = Vec::new();
        out.try_reserve_exact(size)
            .map_err(|_| ConversionError::Range)?;
        out.resize(padding, if n < BigInt::ZERO { 0xff } else { 0 });
        out.extend(bytes);
        Ok(out)
    }

    /// Read an unscaled integer and convert it exactly. The Avro reader
    /// removes the length prefix of `bytes`.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for empty input or a length that
    /// differs from the `fixed` width, and [`ConversionError::Range`] for
    /// more digits than the declared precision. Also rejects values that do
    /// not fit T exactly.
    pub fn read<T: Convert>(&self, bytes: &[u8]) -> Result<T, ConversionError> {
        if self.size.is_some_and(|n| n != bytes.len()) {
            return Err(ConversionError::Invalid);
        }
        self.number(bytes)
    }

    /// Write a value for `apache-avro`, either as a field of a typed record
    /// or inside [`Value::Decimal`](apache_avro::types::Value::Decimal).
    ///
    /// # Errors
    ///
    /// See [`Self::write`].
    pub fn to_avro(&self, value: &impl Operand) -> Result<apache_avro::Decimal, ConversionError> {
        apache_avro::Decimal::new(self.write(value)?).map_err(|_| ConversionError::Invalid)
    }

    /// Read a value that `apache-avro` decoded. Its reader does not compare
    /// the digits with the precision, so this method does.
    ///
    /// The value can come from a writer that used `bytes` where this schema
    /// has `fixed`, or the reverse. Any width is valid here.
    ///
    /// # Errors
    ///
    /// Rejects more digits than the declared precision and values that do
    /// not fit T exactly.
    pub fn from_avro<T: Convert>(
        &self,
        value: &apache_avro::Decimal,
    ) -> Result<T, ConversionError> {
        self.number(&Vec::try_from(value).map_err(|_| ConversionError::Invalid)?)
    }

    fn number<T: Convert>(&self, mut bytes: &[u8]) -> Result<T, ConversionError> {
        if bytes.is_empty() {
            return Err(ConversionError::Invalid);
        }
        // Avro does not require minimal bytes, and some writers add one.
        while let [sign @ (0 | 0xff), rest @ ..] = bytes
            && let [next, ..] = rest
            && (sign ^ next) < 0x80
        {
            bytes = rest;
        }
        // The first byte is now needed, so the magnitude is at least the
        // signed limit of the others. Check it before building an integer.
        if digits(bytes.len() - 1) >= self.precision {
            return Err(ConversionError::Range);
        }
        let n = BigInt::from_signed_bytes_be(bytes);
        let x = Decimal::from_parts(n < BigInt::ZERO, n.into_parts().1, -(self.scale as i64))?;
        if x.precision() > self.precision {
            return Err(ConversionError::Range);
        }
        T::try_from_exact(&x)
    }
}

/// Largest usize P for which 10^P ≤ 2^(8 size − 1), so every P-digit integer fits.
const fn digits(size: usize) -> usize {
    /// The first 180 bits of log10 2 in words of 60 bits, least significant
    /// first. For a factor below 2^67 the error of the product is below
    /// 2^-113. By the continued fraction of log10 2 no such product exceeds
    /// an integer by less than 2^-68, so rounding down is safe.
    const LOG10_2: [u128; 3] = [
        0x0bc1_3569_862a_1e8f,
        0x0c47_c4ac_d605_be48,
        0x04d1_04d4_27de_7fbc,
    ];
    if size == 0 {
        return 0;
    }
    let bits = 8 * size as u128 - 1;
    let [a, b, c] = LOG10_2;
    let n = (bits * a) >> 60;
    let n = (n + bits * b) >> 60;
    let n = (n + bits * c) >> 60;
    if n > usize::MAX as u128 {
        usize::MAX
    } else {
        n as usize
    }
}

#[cfg(test)]
mod tests {
    use numkit::BigUint;

    use super::digits;

    #[test]
    fn count_digits_that_fit() {
        let ten = BigUint::from(10u8);
        let mut power = BigUint::from(1u8);
        let mut p = 0;
        for size in 1..=2000 {
            let limit = BigUint::from(1u8) << (8 * size - 1);
            while &power * &ten <= limit {
                power *= &ten;
                p += 1;
            }
            assert_eq!(digits(size), p, "{size}");
        }
        // floor((8 size - 1) log10 2) with 60 digits of the logarithm.
        assert_eq!(digits(4_152_410), 9_999_999);
        assert_eq!(digits(4_152_411), 10_000_001);
        #[cfg(target_pointer_width = "64")]
        assert_eq!(digits(1 << 60), 2_776_511_644_261_678_565);
        assert_eq!(digits(usize::MAX), usize::MAX);
    }
}
