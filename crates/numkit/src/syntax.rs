//! Byte offsets and causes for malformed decimal text.
//!
//! Use [`check_decimal`] on a failed field to separate syntax errors from
//! destination limits. The check uses constant space and does no conversion.
//! [`crate::batch::BatchError::syntax_error`] checks just the failing row.

use core::fmt;

use crate::{Kind, literal::parse};

/// Why a decimal literal failed its syntax check.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub enum Cause {
    /// No coefficient digit before the exponent or end of the field.
    MissingCoefficient,
    /// An unexpected character in the coefficient.
    InvalidCoefficient,
    /// A second decimal point before the exponent.
    RepeatedPoint,
    /// The exponent marker and optional sign have no following digits.
    MissingExponent,
    /// A character other than an ASCII digit in the exponent after any sign.
    InvalidExponent,
    /// An incomplete or incorrect spelling of infinity or NaN.
    InvalidSpecial,
    /// A character other than an ASCII digit in a NaN payload.
    InvalidPayload,
}

/// First syntax failure within a single decimal field.
#[derive(Clone, Copy, Debug, Eq, PartialEq)]
pub struct Error {
    /// Zero-based byte offset into the original input, including any sign.
    /// Equals the input length if the field ended too soon.
    pub offset: usize,
    /// Reason for rejection.
    pub cause: Cause,
}

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        let reason = match self.cause {
            Cause::MissingCoefficient => "missing coefficient digits",
            Cause::InvalidCoefficient => "invalid coefficient character",
            Cause::RepeatedPoint => "repeated decimal point",
            Cause::MissingExponent => "missing exponent digits",
            Cause::InvalidExponent => "invalid exponent digit",
            Cause::InvalidSpecial => "invalid special value",
            Cause::InvalidPayload => "invalid NaN payload digit",
        };
        write!(f, "{reason} at byte {}", self.offset)
    }
}

impl core::error::Error for Error {}

/// Check a possibly empty run of digits at the end of a field.
const fn digits(len: usize, mut tail: &[u8], cause: Cause) -> Result<(), Error> {
    while let [b'0'..=b'9', rest @ ..] = tail {
        tail = rest;
    }
    if tail.is_empty() {
        Ok(())
    } else {
        Err(Error {
            offset: len - tail.len(),
            cause,
        })
    }
}

/// Locate the mismatch in a keyword declined by the shared prefix scanner.
const fn special(len: usize, mut text: &[u8], mut expected: &[u8]) -> Error {
    while let ([a, rest @ ..], [b, suffix @ ..]) = (text, expected) {
        if a.to_ascii_lowercase() != *b {
            break;
        }
        text = rest;
        expected = suffix;
    }
    Error {
        offset: len - text.len(),
        cause: Cause::InvalidSpecial,
    }
}

/// Check the syntax of one ungrouped decimal field without allocating.
///
/// Accepts an optional sign and either a finite decimal with an optional
/// exponent, an infinity or a NaN with an optional payload. Keywords are
/// case insensitive. Digit counts, exponent magnitude, quantum and support
/// for special values depend on the destination and are checked separately.
/// For example, `"1e99999999999999999999"` has valid syntax even if an exact
/// parser rejects the exponent.
///
/// # Errors
///
/// Returns the first offending byte and its cause. For an incomplete field,
/// the offset is where the next byte was required.
///
/// ```
/// use numkit::syntax::{Cause, Error, check_decimal};
///
/// const BAD: Result<(), Error> = check_decimal("-1.2E+");
/// assert_eq!(BAD, Err(Error { offset: 6, cause: Cause::MissingExponent }));
/// assert_eq!(check_decimal("1.2.3"), Err(Error { offset: 3, cause: Cause::RepeatedPoint }));
/// assert_eq!(check_decimal("+sNaN42"), Ok(()));
/// ```
pub const fn check_decimal(text: &str) -> Result<(), Error> {
    let len = text.len();
    let (_, kind, body) = parse::prefix(text);
    let mut bytes = body.as_bytes();
    match kind {
        Kind::Infinite => return Ok(()),
        Kind::Quiet | Kind::Signaling => return digits(len, bytes, Cause::InvalidPayload),
        Kind::Finite => {}
    }
    match bytes {
        [b'i' | b'I', ..] => return Err(special(len, bytes, b"infinity")),
        [b'n' | b'N', ..] => return Err(special(len, bytes, b"nan")),
        [b's' | b'S', ..] => return Err(special(len, bytes, b"snan")),
        _ => {}
    }
    let (mut any, mut point) = (false, false);
    while let [b, rest @ ..] = bytes {
        let offset = len - bytes.len();
        match *b {
            b'0'..=b'9' => any = true,
            b'.' if !point => point = true,
            b'.' => {
                return Err(Error {
                    offset,
                    cause: Cause::RepeatedPoint,
                });
            }
            b'e' | b'E' if !any => {
                return Err(Error {
                    offset,
                    cause: Cause::MissingCoefficient,
                });
            }
            b'e' | b'E' => {
                let (_, exponent) = parse::sign(rest);
                if exponent.is_empty() {
                    return Err(Error {
                        offset: len,
                        cause: Cause::MissingExponent,
                    });
                }
                return digits(len, exponent, Cause::InvalidExponent);
            }
            _ => {
                return Err(Error {
                    offset,
                    cause: Cause::InvalidCoefficient,
                });
            }
        }
        bytes = rest;
    }
    if any {
        Ok(())
    } else {
        Err(Error {
            offset: len,
            cause: Cause::MissingCoefficient,
        })
    }
}
