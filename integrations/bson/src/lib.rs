#![doc = include_str!("../README.md")]

use bson::{Bson, Decimal128};
use numkit::Bid128;

/// A BSON Decimal128 field holding the word as [`Bid128`].
///
/// Conversions copy all 128 bits, so signed zeros, trailing zeros, NaN
/// diagnostics and redundant encodings survive. Equality is that of
/// [`Bid128`], which compares numbers. `Decimal128` compares bytes.
///
/// ```
/// use bson::{Bson, doc};
/// use numkit::{Bid128, dec};
/// use numkit_bson::BsonDecimal;
///
/// let doc = doc! { "price": BsonDecimal(dec!(1.50 as Bid128)) };
/// assert_eq!(doc.get("price"), Some(&Bson::Decimal128("1.50".parse()?)));
/// let price = BsonDecimal::from(*doc.get_decimal128("price")?);
/// assert_eq!(price.0.to_string(), "1.50");
/// # Ok::<(), Box<dyn std::error::Error>>(())
/// ```
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BsonDecimal(pub Bid128);

impl From<BsonDecimal> for Decimal128 {
    fn from(value: BsonDecimal) -> Self {
        Self::from_bytes(value.0.to_le_bytes())
    }
}

impl From<Decimal128> for BsonDecimal {
    fn from(value: Decimal128) -> Self {
        Self(Bid128::from_le_bytes(value.bytes()))
    }
}

impl From<BsonDecimal> for Bson {
    fn from(value: BsonDecimal) -> Self {
        Self::Decimal128(value.into())
    }
}

#[cfg(feature = "serde")]
mod serde_impl {
    use bson::Decimal128;
    use serde::{Deserialize, Deserializer, Serialize, Serializer};

    use super::BsonDecimal;

    impl Serialize for BsonDecimal {
        fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
            Decimal128::from(*self).serialize(s)
        }
    }

    impl<'de> Deserialize<'de> for BsonDecimal {
        fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
            Decimal128::deserialize(d).map(Self::from)
        }
    }
}
