//! Exact text interchange and context-rounded input.

use core::{fmt, str::FromStr};

use super::{Context, Float};
use crate::{BigUint, Decimal, ParseError, Status};

/// Keep decimal inputs exact until the caller chooses a rounding policy.
enum Literal {
    /// Base-ten input or special value.
    Decimal(Decimal),
    /// Hexadecimal significand and optional binary exponent.
    Hex(Float),
}

/// Recognize decimal syntax or a hexadecimal literal such as `-0x1.fp+4`.
fn literal(s: &str) -> Result<Literal, ParseError> {
    let unsigned = s.strip_prefix(['+', '-']).unwrap_or(s);
    let Some(hex) = unsigned
        .strip_prefix("0x")
        .or_else(|| unsigned.strip_prefix("0X"))
    else {
        return s.parse().map(Literal::Decimal);
    };
    let (digits, exp) = match hex.split_once(['p', 'P']) {
        Some((digits, exp)) => (digits, exp.parse::<i64>().map_err(|_| ParseError)?),
        None => (hex, 0),
    };
    let (whole, frac) = digits.split_once('.').unwrap_or((digits, ""));
    if whole.is_empty() && frac.is_empty()
        || !whole
            .bytes()
            .chain(frac.bytes())
            .all(|b| b.is_ascii_hexdigit())
    {
        return Err(ParseError);
    }
    let exp = exp.checked_sub(4 * frac.len() as i64).ok_or(ParseError)?;
    let sig = BigUint::parse_bytes([whole, frac].concat().as_bytes(), 16).ok_or(ParseError)?;
    Float::from_parts(s.starts_with('-'), sig, exp)
        .map(Literal::Hex)
        .map_err(|_| ParseError)
}

impl FromStr for Float {
    type Err = ParseError;

    fn from_str(s: &str) -> Result<Self, ParseError> {
        match literal(s)? {
            Literal::Hex(x) => Ok(x),
            Literal::Decimal(x) => Self::try_from(&x).map_err(|_| ParseError),
        }
    }
}

impl Context {
    /// Parse a decimal or hexadecimal literal and round once. Hexadecimal
    /// input uses a `0x` prefix and an optional power of two after `p`.
    /// Invalid input produces a quiet NaN and signals conversion syntax
    /// and invalid operation.
    pub fn parse(&mut self, s: &str) -> Float {
        match literal(s) {
            Ok(Literal::Hex(x)) => self.round(&x),
            Ok(Literal::Decimal(x)) => self.from_decimal(&x),
            Err(_) => {
                self.flags |= Status::CONVERSION_SYNTAX;
                self.invalid()
            }
        }
    }
}

impl fmt::Display for Float {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        // Keep compact inputs compact even for enormous binary exponents.
        if self.exp.unsigned_abs() > 4096 {
            if self.neg {
                f.write_str("-")?;
            } else if f.sign_plus() {
                f.write_str("+")?;
            }
            write!(f, "0x{:x}p{:+}", self.sig, self.exp)
        } else {
            self.to_decimal_exact().map_err(|_| fmt::Error)?.fmt(f)
        }
    }
}
