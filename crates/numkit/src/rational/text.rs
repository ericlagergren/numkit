//! Exact rational text, decimal parsing, and rounded display adapters.
use core::{fmt, str::FromStr};

use super::{Parts, Rational32, Rational64, Rational128, Rational256, Wide};
use crate::ConversionError;

/// Validate digits consistently across primitive and arbitrary precision parsers.
fn split(s: &str, max_digits: usize) -> Result<(bool, &str, &str), ConversionError> {
    // Only the leading sign and slash can be present in addition to digits.
    if s.len() > max_digits.saturating_add(2) {
        return Err(ConversionError::Range);
    }
    let unsigned = s.strip_prefix(['+', '-']).unwrap_or(s);
    let (a, d, digits) = match unsigned.split_once('/') {
        Some((a, d)) => (a, d, a.len() + d.len()),
        None => (unsigned, "1", unsigned.len()),
    };
    if a.is_empty() || d.is_empty() || !a.bytes().chain(d.bytes()).all(|c| c.is_ascii_digit()) {
        return Err(ConversionError::Invalid);
    }
    if digits > max_digits {
        return Err(ConversionError::Range);
    }
    Ok((s.starts_with('-'), a, d))
}

/// Parse up to 512 bits before reduction and destination checks.
fn read(s: &str, max_digits: usize) -> Result<Parts, ConversionError> {
    let (neg, a, b) = split(s, max_digits)?;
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
            /// Parse a signed integer or a fraction such as `-3/5`.
            /// The denominator must be unsigned. Count all written digits,
            /// including leading zeros in either component, against `max_digits`
            /// before reduction. For integers the implicit denominator is free.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Range`] for too many digits, a component
            /// magnitude exceeding 512 bits without `alloc`, or a reduced value
            /// outside the destination range. A length check can reject input
            /// before validation. Otherwise malformed syntax gives
            /// [`ConversionError::Invalid`] and a zero denominator gives
            /// [`ConversionError::DivisionByZero`].
            pub fn parse_ratio_with_limit(
                s: &str,
                max_digits: usize,
            ) -> Result<Self, ConversionError> {
                match read(s, max_digits) {
                    #[cfg(feature = "alloc")]
                    Err(ConversionError::Range) => {
                        Self::try_from(super::Rational::parse_ratio_with_limit(s, max_digits)?)
                    }
                    result => Self::fit(result?),
                }
            }

            /// Parse an exact decimal without allocation. An optional sign,
            /// point, repeating block after the point and signed exponent
            /// are accepted. For example, `-0.1(6)` represents −1/6.
            ///
            /// # Errors
            ///
            /// Returns [`ConversionError::Invalid`] for malformed input and
            /// [`ConversionError::Range`] for values outside the reduced
            /// component range or the 154-digit work budget described by
            /// [`Self::parse_decimal_with_limit`].
            pub fn parse_decimal(s: &str) -> Result<Self, ConversionError> {
                Self::parse_decimal_with_limit(s, parse::LIMIT)
            }

            /// Parse a decimal with a caller-selected digit budget.
            /// Without `alloc` the budget is capped at 154 digits.
            /// Both the total count of digits (including leading zeros,
            /// repeating block and exponent digits) and the mantissa
            /// digit count plus the absolute exponent must fit the limit.
            /// With `alloc`, larger inputs can be reduced before narrowing.
            ///
            /// # Errors
            ///
            /// As for [`Self::parse_decimal`]. A length check can reject
            /// oversized input before validating its syntax.
            pub fn parse_decimal_with_limit(
                s: &str,
                max_digits: usize,
            ) -> Result<Self, ConversionError> {
                match parse::bounded(s, max_digits) {
                    #[cfg(feature = "alloc")]
                    Err(ConversionError::Range) if max_digits > parse::LIMIT => {
                        Self::try_from(super::Rational::parse_decimal_with_limit(s, max_digits)?)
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
            fn from_str(s: &str) -> Result<Self, Self::Err> {
                Self::parse_ratio_with_limit(s, usize::MAX)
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
    fn from_str(s: &str) -> Result<Self, Self::Err> {
        Self::parse_ratio_with_limit(s, usize::MAX)
    }
}

#[cfg(feature = "alloc")]
impl super::Rational {
    /// Parse a signed integer or a fraction with an unsigned denominator.
    /// Count all written digits against `max_digits`, including leading zeros
    /// in either component. The sign, slash and an integer's implicit
    /// denominator do not count. Check the budget before allocating
    /// coefficient storage or reducing the ratio.
    ///
    /// # Errors
    ///
    /// Returns [`ConversionError::Range`] for too many digits,
    /// [`ConversionError::Invalid`] for malformed syntax and
    /// [`ConversionError::DivisionByZero`] for a zero denominator.
    /// A length check can reject input before validation.
    ///
    /// ```
    /// use numkit::{ConversionError, Rational};
    ///
    /// let x = Rational::parse_ratio_with_limit("-006/012", 6)?;
    /// assert_eq!(x, Rational::new(-1, 2)?);
    /// assert_eq!(Rational::parse_ratio_with_limit("-006/012", 5), Err(ConversionError::Range));
    /// assert_eq!(Rational::parse_ratio_with_limit("+1", 1)?, Rational::ONE);
    /// # Ok::<(), ConversionError>(())
    /// ```
    pub fn parse_ratio_with_limit(s: &str, max_digits: usize) -> Result<Self, ConversionError> {
        let (neg, a, b) = split(s, max_digits)?;
        let n = crate::BigInt::from(integer(a)?);
        let d = integer(b)?;
        Self::from_ratio(if neg { -n } else { n }, d)
    }
}

#[cfg(feature = "alloc")]
mod decimal;

mod format;
mod parse;
