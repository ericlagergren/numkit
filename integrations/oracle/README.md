# Oracle NUMBER

This standalone adapter supports values exactly representable by a
declared `NUMBER(P,S)`. Choose P from 1 through 38 and S from −84 through
127. Oracle allows a negative scale or a scale greater than precision.
For example, `NUMBER(3,-2)` can hold 99900, and `NUMBER(2,5)` can hold
0.00099. Conversion rejects any lost nonzero digits.

```rust
use numkit::Decimal;
use numkit_oracle::OracleNumber;

type Money = OracleNumber<12, 2>;
let amount = Money::new(&Decimal::new(-12340, 3))?;
let row = db.query_row(
    "SELECT CAST(:1 AS NUMBER(12,2)) FROM dual",
    &[&amount],
)?;
let result: Option<Money> = row.get(0)?;
assert_eq!(result, Some(amount));
```

## Parameters

Use a bound parameter with an explicit SQL `CAST` matching the Rust type.
The driver receives `VARCHAR2(44)` containing the signed coefficient and
a base-ten exponent. The example sends `-1234E-2`, with no decimal or
grouping separator. This fits even at the negative 38-digit coefficient
limit with scale 127. The same bind type applies to `None::<Money>`.

This text path avoids a limitation in oracle 0.6.3. When binding a string
directly as NUMBER, the driver validates digit groups using a `u64`
accumulator. A 38-digit group can overflow in checked builds. Keep the
parameter's default type and perform the conversion in SQL. The adapter
rejects a bind type override to NUMBER. Stored procedures expecting
native NUMBER output binds are outside this scope.

## Reads

Use `OracleNumber::new(&operand)` for exact conversion from a numkit decimal
operand. Both signs of zero become zero. Retrieve the exact value with
`into_fixed()` or `to_decimal()`.

Query results use the driver's plain NUMBER representation or the exact
integer representation used for small integral NUMBER columns. The
adapter checks the value at the requested P and S. It accepts equivalent
scales when only trailing zeros change. Floating-point values and string
columns are rejected. SQL expressions and casts may already have rounded
the returned number. Use `Option<OracleNumber<P,S>>` for nullable values.

## Verification

Run from this directory. Local tests need a C compiler for ODPI-C. They
exercise driver representations, parameter text, conversion boundaries
and malformed input without connecting to a database.

```sh
cargo test --locked
cargo test --locked --test live -- --ignored
```

The second command requires Oracle Client libraries and the environment
variables `NUMKIT_ORACLE_CONNECT`, `NUMKIT_ORACLE_USER` and
`NUMKIT_ORACLE_PASSWORD`. The test executes only SELECT statements against
DUAL and checks nulls, integer columns, signed limits and both scale
extremes.
