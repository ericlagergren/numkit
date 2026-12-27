//! Parenthesized Cartesian notation keeps signs inside each component.
use core::{fmt, str::FromStr};

use super::Complex;

/// The pair syntax was invalid or one scalar failed to parse.
#[derive(Debug, Clone, Copy, Eq, PartialEq)]
pub enum ComplexParseError<E> {
    /// Missing parentheses, an empty component or a misplaced comma.
    Syntax,
    /// The scalar parser rejected the real part.
    Real(E),
    /// The scalar parser rejected the imaginary part.
    Imaginary(E),
}

impl<E: fmt::Display> fmt::Display for ComplexParseError<E> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        match self {
            Self::Syntax => f.write_str("expected (real, imaginary)"),
            Self::Real(e) => write!(f, "invalid real part ({e})"),
            Self::Imaginary(e) => write!(f, "invalid imaginary part ({e})"),
        }
    }
}

impl<E: core::error::Error + 'static> core::error::Error for ComplexParseError<E> {
    fn source(&self) -> Option<&(dyn core::error::Error + 'static)> {
        match self {
            Self::Syntax => None,
            Self::Real(e) | Self::Imaginary(e) => Some(e),
        }
    }
}

impl<T: fmt::Display> fmt::Display for Complex<T> {
    fn fmt(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        write!(f, "({}, {})", self.re, self.im)
    }
}

impl<T: FromStr> FromStr for Complex<T> {
    type Err = ComplexParseError<T::Err>;

    fn from_str(text: &str) -> Result<Self, Self::Err> {
        let (re, im) = text
            .trim()
            .strip_prefix('(')
            .and_then(|v| v.strip_suffix(')'))
            .and_then(|v| v.split_once(','))
            .ok_or(ComplexParseError::Syntax)?;
        let (re, im) = (re.trim(), im.trim());
        if re.is_empty() || im.is_empty() || im.contains(',') {
            return Err(ComplexParseError::Syntax);
        }
        Ok(Self::new(
            re.parse().map_err(ComplexParseError::Real)?,
            im.parse().map_err(ComplexParseError::Imaginary)?,
        ))
    }
}
