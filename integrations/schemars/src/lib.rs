#![doc = include_str!("../README.md")]

use std::borrow::Cow;

use numkit::{
    Bid32, Bid64, Bid96, Bid128, Bid256, Compact64, Decimal, DotNetDecimal, Dpd32, Dpd64, Dpd96,
    Dpd128, Dpd256, Fixed32, Fixed64, Fixed96, Fixed128, Fixed256, Numeric, NumericPrecision,
    Rational, Rational32, Rational64, Rational128, Rational256, Scaled96, Scaled128, Scaled256,
};
use schemars::{JsonSchema, Schema, SchemaGenerator, json_schema};
use serde::{Deserialize, Serialize};

/// Transparent Serde wrapper with a schema for numkit's quoted text.
/// Can also be used as a `#[schemars(with = "...")]` field annotation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Serialize, Deserialize)]
#[serde(transparent)]
pub struct Num<T>(pub T);

/// Grammar common to all five rational widths. An input denominator may
/// have leading zeros but must contain a nonzero digit.
fn rational(generator: &SchemaGenerator) -> Schema {
    let pattern = if generator.contract().is_serialize() {
        "^(0|-?[1-9][0-9]*(/([2-9]|[1-9][0-9]+))?)$"
    } else {
        "^[+-]?[0-9]+(/0*[1-9][0-9]*)?$"
    };
    json_schema!({
        "type": "string",
        "pattern": pattern,
        "description": "Integer or fraction with a positive denominator. Serialization reduces fractions and omits a denominator of one.",
        "examples": ["0", "-2/3", "7"]
    })
}

#[derive(Clone, Copy)]
enum DecimalKind {
    Floating,
    Scaled,
    DotNet,
    Fixed(i16),
}

fn input_pattern(special: bool) -> String {
    let finite = r"([0-9]+(\.[0-9]*)?|\.[0-9]+)([eE][+-]?[0-9]+)?";
    if special {
        format!("^[+-]?({finite}|[iI][nN][fF]([iI][nN][iI][tT][yY])?|[sS]?[nN][aA][nN][0-9]*)$")
    } else {
        format!("^[+-]?{finite}$")
    }
}

fn output_pattern(kind: DecimalKind) -> String {
    let finite = r"(0|[1-9][0-9]*)(\.[0-9]+)?(E[+-][0-9]+)?";
    match kind {
        DecimalKind::Floating => format!("^-?({finite}|Infinity|s?NaN([1-9][0-9]*)?)$"),
        DecimalKind::Scaled => format!("^-?{finite}$"),
        DecimalKind::DotNet => r"^-?(0|[1-9][0-9]*)(\.[0-9]{1,28})?$".into(),
        DecimalKind::Fixed(0) => "^(0|-?[1-9][0-9]*)$".into(),
        DecimalKind::Fixed(scale) if scale < 0 => {
            // Up to 77 coefficient digits. Bound the prefix so a long run
            // of trailing zeros never requires quadratic backtracking.
            format!("^(0|-?[1-9][0-9]{{0,76}}0{{{}}})$", scale.unsigned_abs())
        }
        DecimalKind::Fixed(scale) => format!(r"^-?(0|[1-9][0-9]*)\.[0-9]{{{scale}}}$"),
    }
}

fn decimal(generator: &SchemaGenerator, kind: DecimalKind) -> Schema {
    let pattern = if generator.contract().is_serialize() {
        output_pattern(kind)
    } else {
        input_pattern(matches!(kind, DecimalKind::Floating))
    };
    let mut schema = json_schema!({"type":"string", "pattern": pattern});
    if let DecimalKind::Fixed(scale) = kind {
        schema.insert("x-numkit-scale".into(), scale.into());
    }
    schema
}

macro_rules! scalars {
    ($grammar:expr; $($ty:ident),+) => {$(
        impl JsonSchema for Num<$ty> {
            fn schema_name() -> Cow<'static, str> {
                concat!("Numkit", stringify!($ty)).into()
            }
            fn json_schema(generator: &mut SchemaGenerator) -> Schema {
                $grammar(generator)
            }
        }
    )+};
}

scalars!(rational; Rational32, Rational64, Rational128, Rational256, Rational);
scalars!(|g| decimal(g, DecimalKind::Floating); Bid32, Bid64, Bid96, Bid128, Bid256,
    Dpd32, Dpd64, Dpd96, Dpd128, Dpd256, Decimal);
scalars!(|g| decimal(g, DecimalKind::Scaled); Compact64, Scaled96, Scaled128, Scaled256);
scalars!(|g| decimal(g, DecimalKind::DotNet); DotNetDecimal);

macro_rules! fixed {
    ($($ty:ident),+) => {$(
        impl<const S:i16> JsonSchema for Num<$ty<S>> {
            fn schema_name() -> Cow<'static, str> {
                format!(concat!("Numkit", stringify!($ty), "_{}"), S).into()
            }
            fn json_schema(generator: &mut SchemaGenerator) -> Schema {
                decimal(generator, DecimalKind::Fixed(S))
            }
        }
    )+};
}
fixed!(Fixed32, Fixed64, Fixed96, Fixed128, Fixed256);

impl<const P: i16, const S: i16> JsonSchema for Num<Numeric<P, S>>
where
    (): NumericPrecision<P>,
{
    fn schema_name() -> Cow<'static, str> {
        format!("NumkitNumeric_{P}_{S}").into()
    }
    fn json_schema(generator: &mut SchemaGenerator) -> Schema {
        let mut schema = decimal(generator, DecimalKind::Fixed(S));
        schema.insert("x-numkit-precision".into(), P.into());
        schema
    }
}
