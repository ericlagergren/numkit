//! Exact rational text, decimal parsing, and rounded display adapters.
use core::{fmt, str::FromStr};

use super::{Parts, Rational32, Rational64, Rational128, Rational256, Wide};
use crate::ConversionError;

/// Validate digits consistently across primitive and arbitrary precision parsers.
fn split(s: &str) -> Result<(bool, &str, &str), ConversionError> {
    let unsigned = s.strip_prefix(['+', '-']).unwrap_or(s);
    let (a, d) = unsigned.split_once('/').unwrap_or((unsigned, "1"));
    if a.is_empty() || d.is_empty() || !a.bytes().chain(d.bytes()).all(|c| c.is_ascii_digit()) {
        return Err(ConversionError::Invalid);
    }
    Ok((s.starts_with('-'), a, d))
}

/// Parse up to 512 bits before reduction and destination checks.
fn read(s: &str) -> Result<Parts, ConversionError> {
    let (neg, a, b) = split(s)?;
    let n = Wide::from_str_radix(a, 10).map_err(|_| ConversionError::Range)?;
    let d = Wide::from_str_radix(b, 10).map_err(|_| ConversionError::Range)?;
    if d.bit_len() == 0 {
        return Err(ConversionError::DivisionByZero);
    }
    Ok(Parts { neg, n, d }.reduced())
}

/// Format directly from unsigned magnitudes, including the negative endpoint.
macro_rules! text {
    ($name:ident) => {
        impl $name {
            /// Parse an exact decimal. An optional sign, point, repeating
            /// block after the point and signed exponent are accepted. For
            /// example, `-0.1(6)` represents −1/6.
            ///
            /// The fixed workspace holds 154 digits. It limits both the count
            /// of all written digits and the mantissa digits plus the absolute
            /// exponent. With `alloc`, longer inputs are reduced exactly
            /// before narrowing.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Invalid`] for malformed input and
            /// [`ConversionError::Range`] for values outside the reduced
            /// component range or, without `alloc`, the workspace. The length
            /// check can precede the validation of the syntax.
            pub fn parse_decimal(s: &str) -> Result<Self, ConversionError> {
                match parse::bounded(s) {
                    #[cfg(feature = "alloc")]
                    Err(ConversionError::Range) => {
                        Self::try_from(super::Rational::parse_narrow(s)?)
                    }
                    result => Self::fit(result?),
                }
            }
        }
        impl fmt::Display for $name {
            fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
                let p = self.parts();
                if p.neg {
                    f.write_str("-")?;
                }
                write!(f, "{}", p.n)?;
                if !self.is_integer() {
                    write!(f, "/{}", p.d)?;
                }
                Ok(())
            }
        }
        impl FromStr for $name {
            type Err = ConversionError;
            /// Parse a signed integer or a fraction such as `-3/5`. The
            /// denominator must be unsigned.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] for a component magnitude
            /// exceeding 512 bits without `alloc`, or a reduced value outside
            /// the destination range. Malformed syntax gives
            /// [`ConversionError::Invalid`] and a zero denominator gives
            /// [`ConversionError::DivisionByZero`].
            fn from_str(s: &str) -> Result<Self, Self::Err> {
                match read(s) {
                    #[cfg(feature = "alloc")]
                    Err(ConversionError::Range) => Self::try_from(s.parse::<super::Rational>()?),
                    result => Self::fit(result?),
                }
            }
        }
    };
}
text!(Rational32);
text!(Rational64);
text!(Rational128);
text!(Rational256);

#[cfg(feature = "alloc")]
impl fmt::Display for super::Rational {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "{}", self.numerator())?;
        if !self.is_integer() {
            write!(f, "/{}", self.denominator())?;
        }
        Ok(())
    }
}

/// Read decimal digits of any length. The parser of `BigUint` takes
/// quadratic time, but grouping digits and joining the groups in halves
/// follows the cost of multiplication.
#[cfg(feature = "alloc")]
fn integer(digits: &str) -> Result<crate::BigUint, ConversionError> {
    crate::Coeff::from_text(digits.as_bytes(), digits.len())
        .map(|n| n.big())
        .ok_or(ConversionError::Invalid)
}

#[cfg(feature = "alloc")]
impl FromStr for super::Rational {
    type Err = ConversionError;
    /// Parse a signed integer or a fraction with an unsigned denominator.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Invalid`] for malformed syntax and
    /// [`ConversionError::DivisionByZero`] for a zero denominator.
    ///
    /// ```
    /// use numkit::Rational;
    ///
    /// assert_eq!("-006/012".parse::<Rational>()?, Rational::new(-1, 2)?);
    /// # Ok::<(), numkit::ConversionError>(())
    /// ```
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        let (neg, a, b) = split(s)?;
        let n = crate::BigInt::from(integer(a)?);
        let d = integer(b)?;
        Self::from_ratio(if neg { -n } else { n }, d)
    }
}

#[cfg(feature = "alloc")]
mod decimal;

mod format;
mod parse;
