# numkit-datafusion

Register decimal scalar functions with Apache DataFusion 56.0.0. This
standalone workspace uses Rust 1.95 or later and Arrow 60.3.0. The library
depends on the expression and common crates. The SQL engine is only a
test dependency.

```rust
use arrow_schema::DataType;
use datafusion::prelude::SessionContext;
use numkit::Rounding;
use numkit_datafusion::{divide_to, round_to};

let ctx = SessionContext::new();
let cents = DataType::Decimal128(18, 2);
ctx.register_udf(round_to("cents", cents.clone(), Rounding::HalfEven)?);
ctx.register_udf(divide_to("unit_price", cents, Rounding::HalfUp)?);
```

With decimal columns `price` and `units`, use the registered names in SQL.

```sql
SELECT cents(price) AS bucket, COUNT(*) AS n
FROM items GROUP BY cents(price);

SELECT unit_price(price, units) FROM items;
```

## Policy

Choose the function name, output type and rounding mode at registration.
Each decimal argument keeps its declared width and scale. Non-decimal
inputs need an explicit cast. Both functions accept untyped SQL nulls.
The result always uses the given width, precision and signed scale,
including when all rows are null.

The [Arrow adapter](../arrow/README.md) validates Decimal32, Decimal64,
Decimal128 and Decimal256 inputs and encodes the output. `round_to` rounds
one input to the target scale. `divide_to` rounds the exact quotient to
that scale. Nulls propagate before arithmetic. A non-null zero divisor or
precision overflow fails the query. Row numbers in execution errors are
zero-based offsets within the evaluated batch. Scalar-only calls can
also fail during constant folding.

## Tests

Run `cargo test --locked` here. The [SQL tests](tests/queries.rs) check
planned types, constant expressions, scalar broadcasting, signed scales,
mixed widths, grouped keys, nulls and error propagation.
