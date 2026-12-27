# numkit-protobuf

Exchange exact decimals as the Protocol Buffers message
[`google.type.Decimal`](https://github.com/googleapis/googleapis/blob/master/google/type/decimal.proto),
which holds one string. This standalone package uses
[`prost`](https://docs.rs/prost) and enables numkit's `alloc` feature.

```rust
use numkit::{Bid128, Fixed64, Rounding};
use numkit_protobuf::GoogleDecimal;
use prost::Message;

let price = GoogleDecimal::new(&Fixed64::<2>::from_raw(250))?;
let bytes = price.encode_to_vec();
assert_eq!(bytes, b"\n\x042.50");

let read = GoogleDecimal::decode(&bytes[..])?;
assert_eq!(read.to_exact::<Bid128>()?.to_string(), "2.50");
assert_eq!(read.to_rounded::<Fixed64<0>>(Rounding::HalfEven)?.raw(), 2);
# Ok::<(), Box<dyn std::error::Error>>(())
```

To use the type in generated code, map the message in your build script.

```rust,ignore
prost_build::Config::new()
    .extern_path(".google.type.Decimal", "::numkit_protobuf::GoogleDecimal")
    .compile_protos(&["quote.proto"], &["proto"])?;
```

If another crate already generates the message, move its `value` string
into `GoogleDecimal`.

## Values

| Input | Behavior |
| --- | --- |
| Empty string | Reads as zero. Writing zero always gives digits, such as `0` or `0.00`. |
| Signed zero | Written as `-0` when the source type has one. The peer may drop the sign. |
| Trailing zeros | Written. Reading keeps them if the destination stores a quantum. |
| Infinity, NaN | The grammar has neither. Writing returns `NonFinite` and reading returns `Invalid`. |
| Precision and scale | The message has no limits. `to_exact` rejects a value that does not fit. `to_rounded` rounds once with the mode you pass. |

`GoogleDecimal::new` follows the normalization advice in the message
definition. It omits a plus sign and a zero exponent, starts a fraction
with a zero and writes exponents as `E+8` or `E-7`. It also drops leading
zeros and may move the point, so `2.5E-1` becomes `0.25`. To normalize a
received message, read it as `numkit::Decimal` and write it again.

Decoding a message copies the string without checking it. `to_exact` and
`to_rounded` check the grammar. Digits, one point and a signed exponent
are valid. Spaces, digit separators and other characters are not. An
exponent beyond the range of `numkit::Decimal` also gives `Invalid`. Large
exponents do not expand into digits. Bound the message size before
decoding, since prost allocates the whole string.

Other decimal messages, such as `google.type.Money` with integer units and
nanos, need their own conversion.

## Verification

```sh
cargo test --locked
```

[The tests](tests/message.rs) compare bytes with Python protobuf and check
every string of up to six characters from a small alphabet against the
documented grammar. They also cover nested, truncated and mistyped fields.
