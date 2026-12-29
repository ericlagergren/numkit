# numkit-schemars

Generate JSON Schemas for the quoted strings in numkit's
[Serde representation](../../SUPPORT.md#serde-representation). This
standalone package enables numkit's `alloc` and `serde` features.
`Num<T>` is transparent to Serde. Use it directly or annotate existing
fields with `#[schemars(with = "Num<T>")]` to preserve their Rust types.

```rust
use numkit::{Fixed64, Rational32};
use numkit_schemars::Num;
use schemars::{JsonSchema, generate::SchemaSettings, schema_for};
use serde::Serialize;

#[derive(Serialize, JsonSchema)]
struct Quote {
    #[schemars(with = "Num<Fixed64<2>>")]
    price: Fixed64<2>,
    weight: Num<Rational32>,
}

let quote = Quote {
    price: Fixed64::from_raw(12345),
    weight: Num(Rational32::new(-2, 3)?),
};
let json = serde_json::to_value(quote)?;
assert_eq!(json["price"], "123.45");
assert_eq!(json["weight"], "-2/3");

let input = schema_for!(Quote);
let output = SchemaSettings::draft2020_12().for_serialize()
    .into_generator().into_root_schema_for::<Quote>();
assert!(jsonschema::is_valid(&serde_json::to_value(input)?, &json));
assert!(jsonschema::is_valid(&serde_json::to_value(output)?, &json));
# Ok::<(), Box<dyn std::error::Error>>(())
```

## Input and output

The default deserialization schema describes input syntax. Rational
strings can include a leading plus, leading zeros and reducible fractions
with a strictly positive denominator. Decimal strings allow a point and
a signed exponent. Only IEEE BID and DPD words and arbitrary `Decimal`
accept infinities or NaNs.

The serialization schema describes the spelling produced by `Display`.
A fraction with denominator one becomes an integer. IEEE and arbitrary
decimals retain zero signs, trailing zeros and NaN diagnostics. Fixed
scales and `Numeric<P, S>` use distinct schema definitions, with signed
`x-numkit-scale` and, for `Numeric`, `x-numkit-precision` annotations.

These patterns check the shape of numeric strings. They cannot establish
coprimality, enforce all range and precision limits or certify exactness.
Use numkit's parser or Serde reader for those checks. The schema targets
ordinary quoted values. The opt-in `json_number` adapter has a different
wire format.

Run `cargo test --locked` here to validate real JSON against both schemas.
The [tests](tests/schema.rs) replay quoted scalars from the
[historical Serde corpus](../../crates/numkit/tests/serde_compat.tsv).
They also check that the JSON pair `["1","-0"]` survives conversion to
Cartesian text `(1, -0)` and back with the imaginary zero sign intact.
