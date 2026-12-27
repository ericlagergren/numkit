//! Fixed-length tuples of the existing scalar encodings.
//! Decode through the public constructors to enforce invariants.

use serde::{Deserialize, Deserializer, Serialize, Serializer, de};

use crate::{Ball, Complex, DecimalArithmetic, DecimalConvert, Dual, Interval};
#[cfg(feature = "alloc")]
use crate::{QuadraticSurd, Rational};

/// Keep both components in constructor order, with no restriction on their values.
macro_rules! pair {
    ($ty:ident, $first:ident, $second:ident) => {
        impl<T: Serialize> Serialize for $ty<T> {
            fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
                (&self.$first, &self.$second).serialize(s)
            }
        }

        impl<'de, T: Deserialize<'de>> Deserialize<'de> for $ty<T> {
            fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
                let (a, b) = <(T, T)>::deserialize(d)?;
                Ok(Self::new(a, b))
            }
        }
    };
}
pair!(Complex, re, im);
pair!(Dual, value, derivative);

impl<T: Serialize + DecimalArithmetic + DecimalConvert> Serialize for Interval<T> {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        self.as_bounds().serialize(s)
    }
}

impl<'de, T: Deserialize<'de> + DecimalArithmetic + DecimalConvert> Deserialize<'de>
    for Interval<T>
{
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let (lo, hi) = <(T, T)>::deserialize(d)?;
        Self::new(lo, hi).map_err(de::Error::custom)
    }
}

impl<T: Serialize + DecimalArithmetic> Serialize for Ball<T> {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        (self.center(), self.radius()).serialize(s)
    }
}

impl<'de, T: Deserialize<'de> + DecimalArithmetic> Deserialize<'de> for Ball<T> {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let (center, radius) = <(T, T)>::deserialize(d)?;
        Self::new(center, radius).map_err(de::Error::custom)
    }
}

#[cfg(feature = "alloc")]
impl Serialize for QuadraticSurd {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        self.parts().serialize(s)
    }
}

#[cfg(feature = "alloc")]
impl<'de> Deserialize<'de> for QuadraticSurd {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let (a, q, subtract) = <(Rational, Rational, bool)>::deserialize(d)?;
        if q == Rational::ZERO {
            if subtract {
                return Err(de::Error::custom("negative sign on a zero radical"));
            }
            return Ok(Self::from(a));
        }
        let b = if subtract {
            -Rational::ONE
        } else {
            Rational::ONE
        };
        let x = Self::new(a, b, q).map_err(de::Error::custom)?;
        if x.as_rational().is_some() {
            return Err(de::Error::custom("square radical must be reduced"));
        }
        Ok(x)
    }
}
