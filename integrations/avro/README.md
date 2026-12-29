# numkit-avro

Read and write the Avro
[`decimal`](https://github.com/apache/avro/blob/c5724efd903f9b2a30bb5236f5353f942d7ac1f2/doc/content/en/docs/%2B%2Bversion%2B%2B/Specification/_index.md#decimal)
logical type. The wire form is a big-endian two's-complement integer. The
schema holds the scale. This standalone package uses
[`apache-avro`](https://docs.rs/apache-avro) and enables numkit's `alloc`
feature.

```rust
use apache_avro::{Reader, Schema, Writer, types::Value};
use numkit::Fixed64;
use numkit_avro::AvroDecimal;

let schema = Schema::parse_str(
    r#"{"type": "bytes", "logicalType": "decimal", "precision": 9, "scale": 2}"#,
)?;
let column = AvroDecimal::from_schema(&schema)?;
let price = Fixed64::<2>::from_raw(-12345);

let mut writer = Writer::new(&schema, Vec::new())?;
writer.append_value(Value::Decimal(column.to_avro(&price)?))?;
let file = writer.into_inner()?;

for value in Reader::new(&file[..])? {
    let Value::Decimal(value) = value? else {
        return Err("expected a decimal".into());
    };
    assert_eq!(column.from_avro::<Fixed64<2>>(&value)?, price);
}
# Ok::<(), Box<dyn std::error::Error>>(())
```

Create an `AvroDecimal` from a schema or with `AvroDecimal::bytes(P, S)`
and `AvroDecimal::fixed(n, P, S)`. `to_avro` and `from_avro` exchange
`apache_avro::Decimal`, which also works as a field of a typed Serde record.
`write` and `read` exchange payload bytes for other Avro libraries. Wrap
nullable fields in `Value::Union` or `Option` as usual.

Match `Fixed*` and `Numeric` types to the schema. For example,
`Numeric<9, 2>` covers precision 9 and scale 2. `Scaled*` types take the
scale from the schema. `Decimal` holds any precision.

## Values

| Input | Behavior |
| --- | --- |
| Precision | From 1 through `Context::MAX_PRECISION` digits. Reading and writing reject wider coefficients. |
| Scale | From 0 through the precision. Writing rescales exactly. `with_rounding(mode)` permits rounding. |
| Trailing zeros | The scale decides. 1.5 at scale 2 reads as 1.50. |
| Signed zero | Written as zero |
| Infinity, NaN | Rejected with `NonFinite` |
| `bytes` | Written with as few bytes as the sign allows. Zero is one byte. Reading accepts redundant sign bytes, which some writers add. |
| `fixed(n)` | Sign-extended to n bytes. `read` requires n bytes. |

`fixed(n)` must hold every coefficient of the declared precision, so
`fixed(2)` allows at most four digits. Reading rejects empty payloads and
checks the length against the precision before building an integer.

`apache-avro` drops a `decimal` annotation with invalid attributes and
returns the plain `bytes` or `fixed` schema. `from_schema` rejects those.
It also rejects `big-decimal`, which stores a scale with each value. The
reader in `apache-avro` does not check the digits of a value against the
precision, so convert with `from_avro`. For schemas from an untrusted
source, limit the precision you accept.

## Verification

```sh
cargo test --locked
```

[Scalar tests](tests/scalar.rs) compare payloads with fastavro and Rust
integers, and cover every width through 16 bytes. [Library tests](tests/library.rs)
read and write records, object containers and typed records with
`apache-avro`, starting from a record written by fastavro.
