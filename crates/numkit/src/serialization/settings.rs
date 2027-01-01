//! Versioned context snapshots and stable numeric codes for their components.
use core::fmt;

use serde::{Deserialize, Deserializer, Serialize, Serializer, de};

#[cfg(feature = "apd")]
use crate::Context;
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

#[cfg(feature = "apd")]
impl Serialize for Context {
    fn serialize<S: Serializer>(&self, s: S) -> Result<S::Ok, S::Error> {
        let precision = if self.exact { EXACT } else { self.p };
        if precision <= NARROW {
            (
                1u8,
                precision as u32,
                self.emin,
                self.emax,
                self.clamp,
                self.exact,
                self.rounding,
                self.traps,
                self.status(),
            )
                .serialize(s)
        } else {
            (
                3u8,
                precision,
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
}

/// Largest precision written in version one, as a 32-bit integer.
#[cfg(feature = "apd")]
const NARROW: usize = 10_000_000;
/// Precision field of an exact context. It has no meaning beyond that.
#[cfg(feature = "apd")]
const EXACT: usize = 10_000_000;

/// All versions share the layout of version one apart from the second field.
/// Version two paired the precision with an optional work limit, which no
/// longer exists. Version three has only the precision, as a 64-bit integer.
#[cfg(feature = "apd")]
struct Settings;

#[cfg(feature = "apd")]
impl<'de> de::Visitor<'de> for Settings {
    type Value = Context;

    fn expecting(&self, f: &mut fmt::Formatter<'_>) -> fmt::Result {
        f.write_str("a versioned decimal context")
    }

    fn visit_seq<A: de::SeqAccess<'de>>(self, mut seq: A) -> Result<Context, A::Error> {
        fn next<'de, T: Deserialize<'de>, A: de::SeqAccess<'de>>(
            seq: &mut A,
        ) -> Result<T, A::Error> {
            seq.next_element()?
                .ok_or_else(|| de::Error::custom("missing context field"))
        }
        let version: u8 = next(&mut seq)?;
        let precision = match version {
            1 => {
                let p: u32 = next(&mut seq)?;
                if p as usize > NARROW {
                    return Err(de::Error::custom("invalid version 1 precision"));
                }
                p as usize
            }
            2 => next::<(usize, Option<u64>), _>(&mut seq)?.0,
            3 => next(&mut seq)?,
            _ => return Err(de::Error::custom("unsupported decimal context version")),
        };
        let min = next(&mut seq)?;
        let max = next(&mut seq)?;
        let clamp = next(&mut seq)?;
        let exact = next(&mut seq)?;
        let rounding = next(&mut seq)?;
        let traps = next(&mut seq)?;
        let flags = next(&mut seq)?;
        let base = if exact {
            if precision != EXACT {
                return Err(de::Error::custom("invalid exact context precision"));
            }
            Context::UNLIMITED.with_exponents(min, max)
        } else if (min, max) == (-Context::WIDE_EXPONENT, Context::WIDE_EXPONENT) {
            Context::wide_workspace(precision, rounding)
        } else {
            Context::new(precision).and_then(|cx| cx.with_exponents(min, max))
        };
        let mut cx = base
            .map_err(de::Error::custom)?
            .with_clamp(clamp)
            .with_rounding(rounding)
            .with_traps(traps);
        cx.raise(flags);
        Ok(cx)
    }
}

#[cfg(feature = "apd")]
impl<'de> Deserialize<'de> for Context {
    fn deserialize<D: Deserializer<'de>>(d: D) -> Result<Self, D::Error> {
        d.deserialize_tuple(9, Settings)
    }
}
