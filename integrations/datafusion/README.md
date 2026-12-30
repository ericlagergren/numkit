# numkit-datafusion

Register decimal scalar functions with Apache DataFusion 56.0.0. This
crate uses Rust 1.95 or later and Arrow 60.3.0. The library
depends on the expression and common crates. The SQL engine is only a
test dependency.

```rust
use arrow_schema::DataType;
use datafusion::prelude::SessionContext;
use numkit::Rounding;
use numkit_datafusion::{divide_to, multiply_to, round_to};

fn main() -> datafusion_common::Result<()> {
    let ctx = SessionContext::new();
    let cents = DataType::Decimal128(18, 2);
    ctx.register_udf(round_to("cents", cents.clone(), Rounding::HalfEven)?);
    ctx.register_udf(multiply_to("line_cost", cents.clone(), Rounding::HalfEven)?);
    ctx.register_udf(divide_to("unit_price", cents, Rounding::HalfUp)?);
    Ok(())
}
```

With decimal columns `price` and `units`, use the registered names in SQL.

```sql
SELECT cents(price) AS bucket, COUNT(*) AS n
FROM items GROUP BY cents(price);

SELECT line_cost(price, units), unit_price(price, units) FROM items;
```

## Policy

Choose the function name, output type and rounding mode at registration.
Each decimal argument keeps its declared width and scale. Non-decimal
inputs need an explicit cast. All functions accept untyped SQL nulls.
The result always uses the given width, precision and signed scale,
including when all rows are null.

The [Arrow adapter](../arrow/README.md) validates Decimal32, Decimal64,
Decimal128 and Decimal256 inputs and encodes the output. `round_to` rounds
one input to the target scale. `multiply_to` and `divide_to` round the exact
product or quotient once at that scale. For example, with half-even
rounding to cents, `line_cost` applied to 1.255 and 2.0 gives 2.51.
Rounding the price to cents first would give 2.52. The full product can
exceed 256 bits if the final rounded coefficient fits.

Division by zero and precision overflow fail the query. Each function
reports the first failing row within its batch, counting from zero.
It validates present input coefficients in argument order,
even when the other input is null. Nulls then propagate before arithmetic.
The function checks the rounded result against the output precision
before reading the next row. For example, a precision overflow on row 2
takes precedence over division by zero on row 3. Scalar-only calls can
also fail during constant folding.

## Tests

Run `cargo test --locked` here. The [SQL tests](tests/queries.rs) check
planned types, constant expressions, scalar broadcasting, signed scales,
mixed widths, sliced arrays, grouped keys, nulls and error propagation.
The full-width product test uses two 76-digit coefficients whose product
would produce a false tie if first rounded to fit `Scaled256`.
