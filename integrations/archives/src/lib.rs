#![doc = include_str!("../README.md")]

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Decimal, DotNetDecimal, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision,
    Rational, Rational32, Rational64, Rational128, Rational256, Scaled96, Scaled128, Scaled256,
};
use serde::{
    Serialize,
    de::{
        DeserializeOwned,
        value::{BorrowedBytesDeserializer, Error},
    },
    ser::Error as _,
};

mod bytes;

#[cfg(feature = "borsh")]
mod borsh;

#[cfg(feature = "rkyv")]
mod rkyv;

mod private {
    pub trait Sealed {}
}

/// A numkit scalar with a canonical binary Serde payload. Sealed because
/// the codec assumes a single byte string and a type-specific size bound.
pub trait Number: private::Sealed + Serialize + DeserializeOwned {
    /// Maximum archive payload length, excluding the outer container,
    /// or `None` for arbitrary-precision types.
    const MAX_BYTES: Option<usize>;
}

macro_rules! numbers {
    ($max:expr; $($ty:ty),+) => {$(
        impl private::Sealed for $ty {}
        impl Number for $ty {
            const MAX_BYTES: Option<usize> = $max;
        }
    )+};
}

numbers!(Some(4); Bid32, Dpd32);
numbers!(Some(8); Bid64, Dpd64, Compact64);
numbers!(Some(12); Bid96, Dpd96);
numbers!(Some(16); Bid128, Dpd128, DotNetDecimal);
numbers!(Some(32); Bid256, Dpd256);
// Header, up to eight exponent bytes and a 256-bit magnitude.
numbers!(Some(41); Scaled96, Scaled128, Scaled256);
numbers!(None; Decimal);
numbers!(Some(9); Rational32);
numbers!(Some(17); Rational64);
numbers!(Some(33); Rational128);
numbers!(Some(65); Rational256);
numbers!(None; Rational);

macro_rules! fixed {
    ($($ty:ident),+) => {$(
        impl<const S: i16> private::Sealed for $ty<S> {}
        impl<const S: i16> Number for $ty<S> {
            const MAX_BYTES: Option<usize> = Some(41);
        }
    )+};
}
fixed!(Fixed32, Fixed64, Fixed96, Fixed128, Fixed256);

impl<const P: i16, const S: i16> private::Sealed for Numeric<P, S> where (): NumericPrecision<P> {}
impl<const P: i16, const S: i16> Number for Numeric<P, S>
where
    (): NumericPrecision<P>,
{
    const MAX_BYTES: Option<usize> = Some(41);
}

/// A typed numeric field. The containing schema supplies the number family,
/// width, encoding and any compile-time precision or scale.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Num<T>(pub T);

impl<T: Number> Num<T> {
    /// Encode the numeric payload, without the surrounding archive framing.
    ///
    /// # Errors
    ///
    /// Rejects values beyond the type's serialization or archive size limit.
    pub fn to_bytes(&self) -> Result<Vec<u8>, Error> {
        self.0.serialize(bytes::Capture(|bytes: &[u8]| {
            if T::MAX_BYTES.is_some_and(|max| bytes.len() > max) {
                return Err(Error::custom("number exceeds archive size limit"));
            }
            let mut out = Vec::new();
            out.try_reserve_exact(bytes.len())
                .map_err(|_| Error::custom("archive payload exceeds available memory"))?;
            out.extend_from_slice(bytes);
            Ok(out)
        }))
    }

    /// Decode a complete payload using numkit's binary reader.
    ///
    /// # Errors
    ///
    /// Rejects out-of-range, malformed and noncanonical inputs. The binary
    /// reader can convert exactly across scales. Re-encoding rejects any
    /// such conversion that would change the field's original bytes.
    pub fn from_bytes(bytes: &[u8]) -> Result<Self, Error> {
        if T::MAX_BYTES.is_some_and(|max| bytes.len() > max) {
            return Err(Error::custom("number exceeds archive size limit"));
        }
        let value = T::deserialize(BorrowedBytesDeserializer::<Error>::new(bytes))?;
        value.serialize(bytes::Capture(|canonical: &[u8]| {
            if canonical == bytes {
                Ok(())
            } else {
                Err(Error::custom("noncanonical numeric payload"))
            }
        }))?;
        Ok(Self(value))
    }
}
