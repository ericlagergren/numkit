//! Versioned context snapshots and stable numeric codes for their components.
use core::fmt;

use serde::{Deserialize, Deserializer, Serialize, Serializer, de};

#[cfg(feature = "alloc")]
use crate::{Context, MAX_PRECISION};
use crate::{Rounding, Status};

impl Serialize for Status {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        s.serialize_u16(self.0)
    }
}
impl<'de> Deserialize<'de> for Status {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let bits = u16::deserialize(d)?;
        if bits & !Self::ALL.0 != 0 {
            return Err(de::Error::custom("unknown decimal status bits"));
        }
        Ok(Self(bits))
    }
}

/// Codes are independent of Rust's discriminants and declaration order.
const MODES: [(u8, &str, Rounding); 10] = [
    (0, "HalfEven", Rounding::HalfEven),
    (1, "HalfUp", Rounding::HalfUp),
    (2, "HalfDown", Rounding::HalfDown),
    (3, "Down", Rounding::Down),
    (4, "Up", Rounding::Up),
    (5, "Ceiling", Rounding::Ceiling),
    (6, "Floor", Rounding::Floor),
    (7, "ZeroFiveUp", Rounding::ZeroFiveUp),
    (8, "HalfCeiling", Rounding::HalfCeiling),
    (9, "HalfFloor", Rounding::HalfFloor),
];

impl Serialize for Rounding {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        for (code, name, mode) in MODES {
            if mode == *self {
                return if s.is_human_readable() {
                    s.serialize_str(name)
                } else {
                    s.serialize_u8(code)
                };
            }
        }
        Err(serde::ser::Error::custom("unknown rounding mode"))
    }
}

/// Accept the same names for transient and borrowed strings without allocating.
struct Mode;
impl de::Visitor<'_> for Mode {
    type Value = Rounding;
    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a decimal rounding mode")
    }
    fn visit_str<E: de::Error>(self, v: &str) -> Result<Rounding, E> {
        MODES
            .iter()
            .find(|(_, name, _)| *name == v)
            .map(|x| x.2)
            .ok_or_else(|| E::custom("unknown rounding mode"))
    }
}
impl<'de> Deserialize<'de> for Rounding {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        if d.is_human_readable() {
            return d.deserialize_str(Mode);
        }
        let code = u8::deserialize(d)?;
        MODES
            .iter()
            .find(|x| x.0 == code)
            .map(|x| x.2)
            .ok_or_else(|| de::Error::custom("unknown rounding code"))
    }
}

#[cfg(feature = "alloc")]
impl Serialize for Context {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        (
            1u8,
            self.p as u32,
            self.emin,
            self.emax,
            self.clamp,
            self.exact,
            self.rounding,
            self.traps,
            self.status(),
        )
            .serialize(s)
    }
}
#[cfg(feature = "alloc")]
impl<'de> Deserialize<'de> for Context {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        let (version, p, min, max, clamp, exact, rounding, traps, flags) =
            <(u8, u32, i64, i64, bool, bool, Rounding, Status, Status)>::deserialize(d)?;
        if version != 1 {
            return Err(de::Error::custom("unsupported decimal context version"));
        }
        let precision = usize::try_from(p).map_err(de::Error::custom)?;
        let base = if exact {
            if precision != MAX_PRECISION {
                return Err(de::Error::custom("invalid exact context precision"));
            }
            Self::UNLIMITED
        } else {
            Self::new(precision).map_err(de::Error::custom)?
        };
        let mut cx = base
            .with_exponents(min, max)
            .map_err(de::Error::custom)?
            .with_clamp(clamp)
            .with_rounding(rounding)
            .with_traps(traps);
        cx.raise(flags);
        Ok(cx)
    }
}
