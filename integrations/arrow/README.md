# numkit-arrow

This crate converts nullable decimals to and from Apache
Arrow arrays. It uses Arrow Rust 60.3.0 and the existing
[`ArrowDecimal` codec](../../crates/numkit/src/fixed/arrow.rs). Adding
`numkit-arrow` as a path dependency opts into Arrow and the standard library.
The main `numkit` crate retains its original dependencies and feature set.

```rust
use arrow_array::types::Decimal64Type;
use numkit::Fixed64;
use numkit_arrow::{Error, decode, encode};

fn example() -> Result<(), Error> {
    let rows = [Some(Fixed64::<2>::from_raw(-125)), None];
    let column = encode::<Decimal64Type>(&rows, 12, 3)?;
    assert_eq!(column.value(0), -1250);
    let back = decode(&column)?;
    assert_eq!(back[0].unwrap().scale(), 3);
    assert!(back[1].is_none());
    Ok(())
}
```

## Conversion rules

Select `Decimal32Type`, `Decimal64Type`, `Decimal128Type` or `Decimal256Type`.
Maximum precisions are 9, 18, 38 and 76 decimal digits respectively. Arrow
requires precision of at least one and accepts signed scales from −128
through the declared precision. A coefficient of −3 at scale −2 means −300.

`encode` takes a slice of `Option<T>` where `T` implements `Operand`.
It checks the metadata before allocating output and exactly rescales each
present value. Nonfinite values, precision overflow and inexact rescaling
are errors. Arrow stores both signs of zero as zero. `decode` returns
`Vec<Option<Scaled256>>` at the declared scale. Both conversions preserve
null positions. Decoding ignores payloads under nulls and checks the
precision of every present coefficient.

On failure, `Error.data_type` identifies the column width, precision and
scale. `Error.row` gives the first failing zero-based row relative to the
supplied slice, counting nulls. A metadata error has no row. `Error.source`
preserves the scalar conversion error. Neither call returns partial output.

For row-by-row processing, `decode_iter` checks the metadata up front
and yields a result for each row. A bad coefficient leaves later rows
available. `DecimalBuilder::with_capacity` takes the initial row capacity,
precision and scale. Its `append` method accepts an optional reference to
an operand and checks it immediately. A failed append leaves the builder
unchanged. Call `finish` to obtain the array of accepted rows.

## Parquet DECIMAL columns

Use [`encode_parquet_payloads` and `decode_parquet_payloads`](src/parquet.rs)
for individual PLAIN decimal values in a nullable Arrow binary column.
Encoding accepts an Arrow decimal array or slice and returns a
`LargeBinaryArray`. Decoding accepts both `BinaryArray` and
`LargeBinaryArray` slices. Each null remains a null.

```rust
use arrow_array::{Array, Decimal64Array, types::Decimal64Type};
use numkit::ParquetStorage;
use numkit_arrow::{decode_parquet_payloads, encode_parquet_payloads};

let x = Decimal64Array::from(vec![Some(8), None, Some(-129)])
    .with_precision_and_scale(6, 2)?;
let storage = ParquetStorage::Fixed(3);
let cells = encode_parquet_payloads(&x.slice(1, 2), storage)?;
assert!(cells.is_null(0));
assert_eq!(cells.value(1), &[0xff, 0xff, 0x7f]);
let y = decode_parquet_payloads::<Decimal64Type>(&cells, storage, 6, 2)?;
assert_eq!(y, x.slice(1, 2));
# Ok::<(), Box<dyn std::error::Error>>(())
```

Retain the physical storage, precision and scale from the Parquet schema.
A binary array carries the bytes and validity only. The same coefficient
bytes at a different scale represent a different number. The target
Arrow width may differ if it supports the declared precision. The
[scalar codec](../../crates/numkit/src/fixed/parquet.rs) checks both
the physical width and each present value.

| Storage | Cell representation | Maximum precision |
| --- | --- | ---: |
| `Int32` | Little-endian signed integer | 9 |
| `Int64` | Little-endian signed integer | 18 |
| `Fixed(n)` | Signed big-endian integer in n bytes, 1 ≤ n ≤ 32 | ⌊log₁₀(2⁸ⁿ⁻¹ − 1)⌋ |
| `Bytes` | Signed big-endian integer, 1 to 32 bytes | 76 |

The Parquet scale must be nonnegative and at most the precision.
A negative Arrow scale gives a metadata error even on an empty or
all-null column. The adapter never changes scale implicitly.
Variable-width cells omit the length prefix. Encoding chooses the
shortest signed representation. Decoding accepts redundant sign bytes
within the 32-byte limit. Row errors count nulls and use the supplied
slice as the origin.

For full files pass Arrow decimal arrays in a record batch to
`parquet::arrow::ArrowWriter`. The Parquet library handles schema,
row groups, page encoding, lengths and definition levels. The
[file tests](tests/parquet_files.rs) use Apache Parquet 60.3.0 as a
development dependency. They compare physical values and definition
levels with the adapter and read the file through Arrow in batches
of a different size. They also write a `BYTE_ARRAY` column without
embedded Arrow schema metadata. The [payload tests](tests/parquet_payloads.rs)
check invalid lengths, precision and scale, null payloads and offsets.

## Verification

From this directory, run `cargo test --locked` and
`cargo bench --locked --bench columns`. The [tests](tests/arrays.rs)
pass arrays through an Arrow record batch, slice across validity bytes,
compare with the scalar codec and exercise malformed external columns.

The [benchmark](benches/columns.rs) times 64 conversions per direction on
16,384 signed values with every eleventh row null. Encoding changes the
scale from three to two exactly. Timings include allocation and destruction
of each full result. Buffer byte counts give the capacity retained by one
output, excluding allocator overhead and temporary storage.
