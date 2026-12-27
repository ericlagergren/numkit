# numkit-arrow

This standalone workspace converts nullable decimals to and from Apache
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

`encode` takes a slice of `Option<T>` where `T` implements `DecimalOperand`.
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
