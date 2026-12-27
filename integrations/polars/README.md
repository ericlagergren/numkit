# numkit-polars

Use numkit's rounding modes in native Rust Polars queries. This standalone
workspace pins polars-core and polars-lazy 0.55.2 with decimal support.
The `dtype-u128` feature enables hashing 128-bit decimal grouping keys.
It consumes Polars' own signed 128-bit decimal columns directly. It does
not require the Apache Arrow Rust crate or change numkit's feature set.

```rust
use numkit::Rounding;
use numkit_polars::{divide_to, round_to};
use polars_lazy::prelude::{LazyFrame, col};

fn priced(items: LazyFrame) -> LazyFrame {
    items.select([
        round_to(col("price"), 18, 2, Rounding::HalfEven),
        divide_to(col("price"), col("units"), 18, 2, Rounding::HalfUp)
            .alias("unit_price"),
    ])
}
```

## Policy

Both expressions accept decimal inputs. Cast literals or use
`lit(Scalar::new_decimal(coefficient, precision, scale))` to supply a decimal
scalar. A scalar broadcasts across the other operand. The output name
defaults to that of the first input and can be changed with `alias`.

Set the output precision from 1 to 38 and scale from 0 to the precision.
The schema callback checks types and metadata before execution.
`round_to` rescales a value. `divide_to` retains each input scale until
rounding the quotient directly at the requested scale. Both use
`Scaled128` without passing through a float.

Nulls propagate before arithmetic, including a null divided by zero.
A non-null zero divisor, malformed coefficient or out-of-range result
fails the query. An error's row index is relative to the evaluated batch.

## Verification

Run `cargo test --locked` in this directory. The [lazy queries](tests/queries.rs)
exercise grouped decimal keys, nulls, multiple chunks, scalar broadcasts,
empty columns, declared metadata, overflow and division by zero.
