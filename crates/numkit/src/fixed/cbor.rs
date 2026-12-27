//! CBOR decimal fractions, RFC 8949 sections 3.4.3 and 3.4.4.
//! Only definite-length items are supported.
use ConversionError::{Invalid, Range};
use ruint::aliases::U256;

use super::Scaled256;
use crate::{ConversionError, DecimalConvert, DecimalOperand};

/// Write a finite decimal into `out` and return the prefix containing the
/// complete CBOR decimal fraction. A 42-byte buffer fits every supported value.
///
/// Tag 4 wraps the pair `[exponent, mantissa]` from the exact [`Scaled256`]
/// conversion. The exponent is the negative of the scale. The mantissa
/// uses a CBOR integer when possible and a bignum otherwise. Zero loses
/// its sign.
///
/// ```
/// use numkit::{ConversionError, Fixed64, write_cbor_decimal};
///
/// let price = Fixed64::<2>::from_raw(125);
/// let mut buf = [0; 42];
/// let item = write_cbor_decimal(&price, &mut buf)?;
/// assert_eq!(item, [0xc4, 0x82, 0x21, 0x18, 125]); // 4([-2, 125])
///
/// let mut short = [0xff; 4];
/// assert_eq!(write_cbor_decimal(&price, &mut short), Err(ConversionError::Invalid));
/// assert_eq!(short, [0xff; 4]);
/// # Ok::<(), ConversionError>(())
/// ```
///
/// # Errors
///
/// Returns the exact conversion error or [`ConversionError::Invalid`] if
/// the buffer is too short. Either failure leaves `out` unchanged.
pub fn write_cbor_decimal<'a>(
    x: &impl DecimalOperand,
    out: &'a mut [u8],
) -> Result<&'a [u8], ConversionError> {
    let x = Scaled256::try_from_exact(x)?;
    let mut buf = [0; 42];
    let mut cursor = buf.as_mut_slice();
    put(&mut cursor, &[0xc4, 0x82])?;
    let exponent = -i64::from(x.scale());
    if exponent < 0 {
        head(&mut cursor, 0x20, (!exponent) as u64)?
    } else {
        head(&mut cursor, 0, exponent as u64)?
    }
    let neg = x.is_sign_negative();
    let word = U256::from_limbs(x.raw());
    let arg = if neg { !word } else { word };
    if arg.bit_len() <= 64 {
        head(&mut cursor, if neg { 0x20 } else { 0 }, arg.wrapping_to())?;
    } else {
        put(&mut cursor, &[if neg { 0xc3 } else { 0xc2 }])?;
        let n = arg.bit_len().div_ceil(8);
        head(&mut cursor, 0x40, n as u64)?;
        put(
            &mut cursor,
            arg.to_be_bytes::<32>().get(32 - n..).ok_or(Range)?,
        )?;
    }
    let len = 42 - cursor.len();
    let dst = out.get_mut(..len).ok_or(Invalid)?;
    dst.copy_from_slice(buf.get(..len).ok_or(Range)?);
    Ok(dst)
}

/// Append a fixed slice without unchecked indexing.
fn put(out: &mut &mut [u8], bytes: &[u8]) -> Result<(), ConversionError> {
    let dest = out.split_off_mut(..bytes.len()).ok_or(Range)?;
    dest.copy_from_slice(bytes);
    Ok(())
}

/// Preferred argument width for a CBOR initial byte.
fn head(out: &mut &mut [u8], major: u8, arg: u64) -> Result<(), ConversionError> {
    let (extra, n) = match arg {
        0..=23 => return put(out, &[major | arg as u8]),
        24..=255 => (24, 1),
        256..=65535 => (25, 2),
        65536..=4294967295 => (26, 4),
        _ => (27, 8),
    };
    put(out, &[major | extra])?;
    put(out, arg.to_be_bytes().get(8 - n..).ok_or(Range)?)
}

/// Read a definite-length item header, accepting nonpreferred widths.
fn header(input: &mut &[u8]) -> Result<(u8, u64), ConversionError> {
    let (&byte, rest) = input.split_first().ok_or(Invalid)?;
    let extra = byte & 31;
    if extra > 27 {
        return Err(Invalid);
    }
    let major = byte >> 5;
    if extra < 24 {
        *input = rest;
        return Ok((major, u64::from(extra)));
    }
    let (bytes, rest) = rest
        .split_at_checked(1usize << (extra - 24))
        .ok_or(Invalid)?;
    *input = rest;
    Ok((
        major,
        bytes.iter().fold(0u64, |x, b| (x << 8) | u64::from(*b)),
    ))
}

/// Decode one complete CBOR tag 4 item as `mantissa × 10^exponent`.
///
/// The result keeps the encoded scale, including trailing zeros.
/// Nonpreferred integer widths are accepted. Pass only the bytes returned by
/// [`write_cbor_decimal`] when decoding from a larger buffer.
///
/// ```
/// use numkit::{ConversionError, read_cbor_decimal};
///
/// // 4([-2, 120]) represents 1.20.
/// let x = read_cbor_decimal(&[0xc4, 0x82, 0x21, 0x18, 120])?;
/// assert_eq!(x.scale(), 2);
/// assert_eq!(x.to_string(), "1.20");
/// assert_eq!(read_cbor_decimal(&[0xc4, 0x82, 0, 1, 0]), Err(ConversionError::Invalid));
/// # Ok::<(), ConversionError>(())
/// ```
///
/// # Errors
///
/// Malformed items, indefinite lengths and trailing bytes return
/// [`ConversionError::Invalid`]. A bignum longer than 32 bytes, a mantissa
/// outside the signed 256-bit range or a scale outside `i32` returns
/// [`ConversionError::Range`].
pub fn read_cbor_decimal(mut input: &[u8]) -> Result<Scaled256, ConversionError> {
    if header(&mut input)? != (6, 4) || header(&mut input)? != (4, 2) {
        return Err(Invalid);
    }
    let (major, arg) = header(&mut input)?;
    let s = match major {
        0 => -i128::from(arg),
        1 => i128::from(arg) + 1,
        _ => return Err(Invalid),
    };
    let scale = i32::try_from(s).map_err(|_| Range)?;
    let (major, arg) = header(&mut input)?;
    let (neg, m) = match (major, arg) {
        (0 | 1, n) => (major == 1, U256::from(n)),
        (6, 2 | 3) => {
            let (kind, n) = header(&mut input)?;
            if kind != 2 || n != input.len() as u64 {
                return Err(Invalid);
            }
            if n > 32 {
                return Err(Range);
            }
            let word = U256::try_from_be_slice(input).ok_or(Range)?;
            input = &[];
            (arg == 3, word)
        }
        _ => return Err(Invalid),
    };
    if !input.is_empty() {
        return Err(Invalid);
    }
    if m.bit(255) {
        return Err(Range);
    }
    let raw = if neg { !m } else { m };
    Ok(Scaled256::new(raw.into_limbs(), scale))
}
