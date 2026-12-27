# numkit-bson

Store `Bid128` as BSON Decimal128. Both are the same IEEE 754 word with a
binary integer coefficient. BSON writes it in little-endian order. This
standalone package keeps the [`bson`](https://docs.rs/bson) crate out of
the core dependency graph.

`BsonDecimal` converts to and from `bson::Decimal128`. Enable the `serde`
feature to use it for fields, options and arrays in typed documents.

```rust
# #[cfg(feature = "serde")]
# {
use bson::{deserialize_from_slice, doc, serialize_to_vec};
use numkit::{Bid128, DecimalConvert, Fixed64};
use numkit_bson::BsonDecimal;
use serde::{Deserialize, Serialize};

#[derive(Deserialize, Serialize)]
struct Trade {
    price: BsonDecimal,
    fee: Option<BsonDecimal>,
}

let price = Fixed64::<2>::from_raw(12350);
let trade = Trade {
    price: BsonDecimal(Bid128::try_from_exact(&price)?),
    fee: None,
};
let bytes = serialize_to_vec(&trade)?;
let decimal: bson::Decimal128 = "123.50".parse()?;
assert_eq!(bytes, doc! { "price": decimal, "fee": null }.to_vec()?);

let back: Trade = deserialize_from_slice(&bytes)?;
assert_eq!(Fixed64::<2>::try_from_exact(&back.price.0)?, price);
# }
# Ok::<(), Box<dyn std::error::Error>>(())
```

Use `BsonDecimal` even for fields that already have type `Bid128`. The
[Serde support in numkit](../../SUPPORT.md#binary-decimal-fields) writes
`Bid128` as big-endian BSON binary data, which MongoDB does not treat as
a number. `BsonDecimal` rejects doubles, integers, strings and binary data.

## Values

| Input | Behavior |
| --- | --- |
| Signed zero, infinity | Preserved |
| NaN | Sign, signaling bit and payload preserved |
| Trailing zeros | Preserved with the exponent, so 1.5 and 1.50 have different bytes |
| Redundant encodings | Copied. A coefficient above 34 digits reads as zero. Call `canonical()` on the word to replace it. |

Decimal128 holds 34 digits with exponents from −6176 through 6111.
Convert other numkit types with [`DecimalConvert`](../../SUPPORT.md#conversion).
`Bid128::try_from_exact` rejects lost digits and `try_from_rounded` takes a
rounding mode. `Fixed*` and `Numeric` drop the sign of zero.

Extended JSON stores text instead of the word. The `bson` crate writes
every NaN as `NaN`, without its sign, signaling bit or payload, and
replaces redundant coefficients with zero. It rejects text that would need
rounding.

## Verification

```sh
cargo test --locked
cargo test --locked --all-features
```

[Word tests](tests/words.rs) use bytes from PyMongo and compare text
input with the parser in `bson`. [Document tests](tests/documents.rs) cover
typed fields, raw words, wrong types and truncation. The
[corpus test](tests/corpus.rs) reads the seven Decimal128 files from the
[MongoDB BSON corpus](https://github.com/mongodb/specifications/tree/49d9ac24315a5d4b3d0ab367bdc42b4374dd5e6d/source/bson-corpus/tests).
They are not included here because they have a different license. Download
them and set `NUMKIT_BSON_CORPUS` to their directory.

```sh
cargo test --locked --all-features --test corpus -- --ignored
```
