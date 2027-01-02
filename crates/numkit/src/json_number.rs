//! Read and write decimal fields as unquoted JSON numbers with `serde_json`.
//!
//! Ordinary `serde` output quotes a decimal. Use `#[serde(with = "numkit::json_number")]`
//! where a schema requires a number, [`option`] for nullable fields and
//! [`JsonNumber`] for collection elements. The `serde_json` feature enables
//! both `serde` and `alloc`.
//!
//! ```
//! # #[cfg(feature = "apd")] {
//! use numkit::{Decimal, Fixed64, json_number::JsonNumber};
//! use serde::{Deserialize, Serialize};
//!
//! #[derive(Deserialize, Serialize)]
//! struct Invoice {
//!     #[serde(with = "numkit::json_number")]
//!     total: Fixed64<2>,
//!     #[serde(default, with = "numkit::json_number::option")]
//!     tax: Option<Decimal>,
//!     rates: Vec<JsonNumber<Decimal>>,
//! }
//!
//! let text = r#"{"total":"3.70","rates":[0.10000000000000000001]}"#;
//! let invoice: Invoice = serde_json::from_str(text)?;
//! assert_eq!(invoice.total.raw(), 370);
//! assert_eq!(serde_json::to_string(&invoice)?,
//!            r#"{"total":3.70,"tax":null,"rates":[0.10000000000000000001]}"#);
//! # }
//! # Ok::<(), serde_json::Error>(())
//! ```
//!
//! # When do digits survive?
//!
//! Deserialize directly from JSON text or bytes. The destination parser
//! receives the original digits of a number or decimal string. Fixed point
//! requires an exact fit. BID and DPD may round. Output uses `Display` and
//! rejects NaN and infinity. Binary formats use ordinary Serde encoding.
//!
//! Avoid [`serde_json::Value`] when the original digits matter. It can
//! store a fraction as an `f64` and supply newly formatted text to this
//! adapter. For example, `0.10000000000000000001` can arrive as `0.1`.
//! The adapter cannot detect that loss from the text. Also avoid `Value`
//! when validating input shape, since `serde_json` can interpret an object
//! starting with the private `$serde_json::private::RawValue` key as the
//! JSON text it contains.
//!
//! Flattened fields and untagged enums can instead pass an `f64` directly.
//! The adapter rejects such floats unless you opt into [`shortest`].
//! Buffered strings and integers still work.

use alloc::string::{String, ToString};
use core::{fmt, marker::PhantomData, str::FromStr};

use ::serde_json::value::RawValue;
use serde::{Deserialize, Deserializer, Serialize, Serializer, de, ser};

/// A decimal whose JSON form is a number. Use it for the elements of
/// a collection, where `#[serde(with = "...")]` does not apply.
#[derive(Clone, Copy, Debug, Default, Eq, Hash, Ord, PartialEq, PartialOrd)]
#[repr(transparent)]
pub struct JsonNumber<T>(pub T);

impl<T: fmt::Display + Serialize> Serialize for JsonNumber<T> {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        serialize(&self.0, s)
    }
}

impl<'de, T: Deserialize<'de> + FromStr<Err: fmt::Display>> Deserialize<'de> for JsonNumber<T> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        deserialize(d).map(Self)
    }
}

/// Write the decimal's [`fmt::Display`] text as an unquoted JSON number.
/// This keeps trailing zeros and avoids conversion to a binary float.
/// Binary serializers use the type's ordinary Serde representation.
///
/// ```
/// use numkit::Fixed64;
/// use serde::Serialize;
///
/// #[derive(Serialize)]
/// struct Price(#[serde(serialize_with = "numkit::json_number::serialize")] Fixed64<2>);
///
/// assert_eq!(serde_json::to_string(&Price(Fixed64::from_raw(190)))?, "1.90");
/// # Ok::<(), serde_json::Error>(())
/// ```
///
/// # Errors
///
/// Rejects NaN and infinities.
pub fn serialize<T: fmt::Display + Serialize, S: Serializer>(
    x: &T,
    s: S,
) -> Result<S::Ok, S::Error> {
    if !s.is_human_readable() {
        return x.serialize(s);
    }
    // The only decimal text outside the JSON grammar is a special value.
    RawValue::from_string(x.to_string())
        .map_err(|_| ser::Error::custom("JSON numbers must be finite"))?
        .serialize(s)
}

/// Parse a JSON number or decimal string directly with the destination
/// type's parser. Fixed-point inputs must fit exactly. BID and DPD
/// inputs round to the format's precision.
///
/// ```
/// use numkit::Fixed64;
/// use serde::Deserialize;
///
/// #[derive(Deserialize)]
/// struct Price(#[serde(deserialize_with = "numkit::json_number::deserialize")] Fixed64<2>);
///
/// for json in ["1.25", r#""1.25""#] {
///     assert_eq!(serde_json::from_str::<Price>(json)?.0.raw(), 125);
/// }
/// assert!(serde_json::from_str::<Price>("1.255").is_err());
/// # Ok::<(), serde_json::Error>(())
/// ```
///
/// # Errors
///
/// Rejects other JSON values, parse errors and numbers presented directly
/// as binary floats. See [`shortest::deserialize`] to allow the latter.
/// A [`serde_json::Value`] can hide prior rounding by supplying text.
pub fn deserialize<'de, T, D>(d: D) -> Result<T, D::Error>
where
    T: Deserialize<'de> + FromStr<Err: fmt::Display>,
    D: Deserializer<'de>,
{
    if d.is_human_readable() {
        d.deserialize_newtype_struct(TOKEN, Number::<T, false>::STREAMED)
    } else {
        T::deserialize(d)
    }
}

/// Name that makes `serde_json` pass the text of a value through, as it does
/// for [`RawValue`]. Every other deserializer ignores it. The name is not
/// documented, so the tests also cover numbers that need the raw text.
const TOKEN: &str = "$serde_json::private::RawValue";

/// Accepts raw text from `serde_json` and buffered values from untagged
/// enums and flattened fields.
///
/// `SHORTEST` also accepts a buffered float.
struct Number<T, const SHORTEST: bool> {
    /// Whether the value comes from a buffer. A map there is an object in
    /// the input, not raw text, even if it has the right key.
    buffered: bool,
    /// Result of the conversion.
    value: PhantomData<T>,
}

impl<T, const SHORTEST: bool> Number<T, SHORTEST> {
    /// Visitor for the original deserializer.
    const STREAMED: Self = Self {
        buffered: false,
        value: PhantomData,
    };
}

/// Buffered integers no longer have a JSON token. Reconstruct just the
/// signed decimal digits on the stack for the generic FromStr contract.
fn integer<T: FromStr<Err: fmt::Display>, E: de::Error>(negative: bool, n: u64) -> Result<T, E> {
    let mut buf = [b'-'; 21];
    let digits = crate::bounded::compact::compact_digits(u128::from(n));
    let start = buf.len() - digits;
    crate::literal::format::put(buf.split_at_mut(start).1, n);
    let text =
        core::str::from_utf8(buf.split_at(start - usize::from(negative)).1).map_err(E::custom)?;
    text.parse().map_err(E::custom)
}

impl<'de, T: FromStr<Err: fmt::Display>, const SHORTEST: bool> de::Visitor<'de>
    for Number<T, SHORTEST>
{
    type Value = T;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a JSON number or a decimal string")
    }

    fn visit_map<A: de::MapAccess<'de>>(self, mut map: A) -> Result<T, A::Error> {
        if self.buffered || map.next_key::<String>()?.as_deref() != Some(TOKEN) {
            return Err(de::Error::invalid_type(de::Unexpected::Map, &self));
        }
        let raw = map.next_value::<String>()?;
        if map.next_key::<de::IgnoredAny>()?.is_some() {
            return Err(de::Error::invalid_type(de::Unexpected::Map, &self));
        }
        // Only numbers start with a digit or minus sign.
        match raw.as_bytes().first() {
            Some(b'-' | b'0'..=b'9') => self.visit_str(&raw),
            Some(b'"') => {
                let text = ::serde_json::from_str::<String>(&raw).map_err(de::Error::custom)?;
                self.visit_str(&text)
            }
            _ => Err(de::Error::custom(
                "expected a JSON number or a decimal string",
            )),
        }
    }

    fn visit_newtype_struct<D: Deserializer<'de>>(self, d: D) -> Result<T, D::Error> {
        d.deserialize_any(Self {
            buffered: true,
            ..self
        })
    }

    fn visit_str<E: de::Error>(self, s: &str) -> Result<T, E> {
        s.parse().map_err(E::custom)
    }

    fn visit_i64<E: de::Error>(self, n: i64) -> Result<T, E> {
        integer(n < 0, n.unsigned_abs())
    }

    fn visit_u64<E: de::Error>(self, n: u64) -> Result<T, E> {
        integer(false, n)
    }

    fn visit_f64<E: de::Error>(self, n: f64) -> Result<T, E> {
        if SHORTEST {
            return self.visit_str(&n.to_string());
        }
        Err(E::custom(
            "this number was buffered as a binary float, so its digits are lost",
        ))
    }
}

/// Accept a buffered binary float using its shortest round-trip decimal.
///
/// Use `#[serde(with = "numkit::json_number::shortest")]` only when
/// losing input precision and trailing zeros is acceptable. Different
/// input numbers can produce the same `f64`. Direct JSON input and output
/// follow the [ordinary adapter](crate::json_number).
pub mod shortest {
    pub use super::serialize;
    use super::{Deserialize, Deserializer, FromStr, Number, TOKEN, fmt};

    /// Like [`super::deserialize`], but accept an already buffered `f64`
    /// by parsing the shortest decimal that round-trips to that float.
    /// Once buffering has occurred the original digits cannot be recovered.
    ///
    /// ```
    /// # #[cfg(feature = "apd")] {
    /// use numkit::Decimal;
    /// use serde::Deserialize;
    ///
    /// #[derive(Deserialize)]
    /// struct Rate(#[serde(with = "numkit::json_number::shortest")] Decimal);
    ///
    /// let text = "0.10000000000000000001";
    /// assert_eq!(serde_json::from_str::<Rate>(text)?.0.to_string(), text);
    /// let buffered: serde_json::Value = serde_json::from_str(text)?;
    /// assert_eq!(serde_json::from_value::<Rate>(buffered)?.0.to_string(), "0.1");
    /// # }
    /// # Ok::<(), serde_json::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects other JSON values and numbers that the type cannot parse.
    pub fn deserialize<'de, T, D>(d: D) -> Result<T, D::Error>
    where
        T: Deserialize<'de> + FromStr<Err: fmt::Display>,
        D: Deserializer<'de>,
    {
        if d.is_human_readable() {
            d.deserialize_newtype_struct(TOKEN, Number::<T, true>::STREAMED)
        } else {
            T::deserialize(d)
        }
    }
}

/// Map a nullable JSON number to `Option<T>`.
///
/// Add `#[serde(default, with = "numkit::json_number::option")]` to
/// accept both a missing field and explicit `null` as `None`. Serialization
/// writes `None` as `null` unless the field is skipped.
pub mod option {
    use super::{Deserialize, Deserializer, FromStr, JsonNumber, Serialize, Serializer, fmt};

    /// Write `Some(x)` as an unquoted JSON number and `None` as `null`.
    /// To omit the field entirely, add `skip_serializing_if = "Option::is_none"`.
    ///
    /// ```
    /// use numkit::Fixed64;
    /// use serde::Serialize;
    ///
    /// #[derive(Serialize)]
    /// struct Fee(#[serde(with = "numkit::json_number::option")] Option<Fixed64<2>>);
    ///
    /// assert_eq!(serde_json::to_string(&Fee(None))?, "null");
    /// assert_eq!(serde_json::to_string(&Fee(Some(Fixed64::ZERO)))?, "0.00");
    /// # Ok::<(), serde_json::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects NaN and infinities.
    pub fn serialize<T: fmt::Display + Serialize, S: Serializer>(
        x: &Option<T>,
        s: S,
    ) -> Result<S::Ok, S::Error> {
        x.as_ref().map(JsonNumber).serialize(s)
    }

    /// Read `null` as `None` and a number or decimal string as `Some(x)`.
    /// Add `default` to handle a missing field, which Serde otherwise rejects
    /// before calling this function.
    ///
    /// ```
    /// use numkit::Fixed64;
    /// use serde::Deserialize;
    ///
    /// #[derive(Deserialize)]
    /// struct Order {
    ///     #[serde(with = "numkit::json_number::option", default)]
    ///     fee: Option<Fixed64<2>>,
    /// }
    ///
    /// for json in ["{}", r#"{"fee":null}"#] {
    ///     assert_eq!(serde_json::from_str::<Order>(json)?.fee, None);
    /// }
    /// let order: Order = serde_json::from_str(r#"{"fee":0}"#)?;
    /// assert_eq!(order.fee, Some(Fixed64::ZERO));
    /// # Ok::<(), serde_json::Error>(())
    /// ```
    ///
    /// # Errors
    ///
    /// Rejects other JSON values and numbers that the type cannot parse.
    pub fn deserialize<'de, T, D>(d: D) -> Result<Option<T>, D::Error>
    where
        T: Deserialize<'de> + FromStr<Err: fmt::Display>,
        D: Deserializer<'de>,
    {
        Option::<JsonNumber<T>>::deserialize(d).map(|x| x.map(|JsonNumber(x)| x))
    }
}
