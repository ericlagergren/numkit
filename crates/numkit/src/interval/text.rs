//! Interval literals in the bracketed form that Display writes.

use core::{cmp::Ordering, str::FromStr};

use super::{Ceiling, ConversionError, Floor, Interval, IntervalEndpoint};
use crate::literal::finite_order;
#[cfg(feature = "alloc")]
use crate::{Decimal, ParseError};

/// Split `[lower, upper]` into its trimmed endpoints. The scalar parsers
/// reject empty text, and any further comma or bracket.
fn endpoints(s: &str) -> Result<(&str, &str), ConversionError> {
    let (lo, hi) = s
        .trim()
        .strip_prefix('[')
        .and_then(|s| s.strip_suffix(']'))
        .and_then(|s| s.split_once(','))
        .ok_or(ConversionError::Invalid)?;
    Ok((lo.trim(), hi.trim()))
}

/// Read `[lower, upper]`, rounding the lower endpoint down and the upper
/// endpoint up. The result contains the interval as written.
///
/// Text from Display reads back exactly. The order of the endpoints is
/// checked before rounding, whatever the number of digits.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for malformed text or reversed
/// endpoints, [`ConversionError::NonFinite`] for an infinity or NaN and
/// [`ConversionError::Range`] if an endpoint does not fit. Exponents
/// beyond about 10¹⁸ are malformed, as for `parse_exact`.
///
/// ```
/// use numkit::{ConversionError, Fixed64, Interval};
/// type Cents = Interval<Fixed64<2>>;
/// let x: Cents = "[-0.125, 0.333]".parse()?;
/// assert_eq!(x.to_string(), "[-0.13, 0.34]");
/// assert_eq!(x.to_string().parse(), Ok(x));
/// assert_eq!("[0.339, 0.331]".parse::<Cents>(), Err(ConversionError::Invalid));
/// # Ok::<(), ConversionError>(())
/// ```
impl<T: IntervalEndpoint> FromStr for Interval<T> {
    type Err = ConversionError;

    fn from_str(s: &str) -> Result<Self, ConversionError> {
        let (lo, hi) = endpoints(s)?;
        if finite_order(lo, hi)? == Ordering::Greater {
            return Err(ConversionError::Invalid);
        }
        Self::new(T::literal_bound(lo, Floor)?, T::literal_bound(hi, Ceiling)?)
    }
}

/// Read `[lower, upper]` exactly.
///
/// # Errors
///
/// Returns [`ConversionError::Invalid`] for malformed text or reversed
/// endpoints and [`ConversionError::NonFinite`] for an infinity or NaN.
#[cfg(feature = "alloc")]
impl FromStr for Interval<Decimal> {
    type Err = ConversionError;

    fn from_str(s: &str) -> Result<Self, ConversionError> {
        let (lo, hi) = endpoints(s)?;
        let read = |s: &str| s.parse().map_err(|_: ParseError| ConversionError::Invalid);
        Self::new(read(lo)?, read(hi)?)
    }
}
