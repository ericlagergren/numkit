# ClickHouse Decimal columns

Use `ClickHouseDecimal<P, S>` in an official ClickHouse Rust client row.
This standalone crate depends on numkit with allocation support and Serde.
The client itself is a development dependency. Applications choose their
own client features.

```rust
use clickhouse::Row;
use numkit_clickhouse::ClickHouseDecimal;
use serde::{Deserialize, Serialize};

#[derive(Row, Serialize, Deserialize)]
struct Entry {
    amount: Option<ClickHouseDecimal<12, 2>>,
}

let entry = Entry { amount: Some("-12.34".parse()?) };
```

The field above matches `Nullable(Decimal(12,2))`. Use `None` for SQL NULL.
See the [live test](tests/live.rs) for a complete insert and query.

## Conversion

Use `new(&operand)` to rescale a numkit decimal operand exactly or
`try_from(numeric)` for a `Numeric<P, S>` with matching parameters.
`into_numeric()` returns that constrained type. `to_decimal()` keeps the
column's exponent −S. Both signs of zero yield the same coefficient.
Precision P ranges from 1 through 76 at compile time. Conversion rejects
scales outside 0 through P, nonfinite inputs, lost nonzero digits and
coefficient magnitudes at or above 10^P.

ClickHouse RowBinary stores only the signed coefficient in little-endian
order. Match both P and S to the table or query, including for nullable
fields. The driver's schema check verifies integer width. It cannot detect
two scales using the same width, which can silently change the value.

| Precision P | SQL alias at maximum P | RowBinary storage |
| --- | --- | --- |
| 1–9 | `Decimal32(S)` | 4 bytes |
| 10–18 | `Decimal64(S)` | 8 bytes |
| 19–38 | `Decimal128(S)` | 16 bytes |
| 39–76 | `Decimal256(S)` | 32 bytes |

The 0.15.3 client supports schema validation through Decimal128. Its
validator does not recognize Decimal256 fields. For Decimal256, restrict
`client.clone().with_validation(false)` to queries where you control the
entire RowBinary schema, column order and nullability. The adapter encodes
the 256-bit coefficient as four little-endian words and checks the full
precision limit on reads. Prefer explicit column lists.

Human-readable Serde formats use a decimal string. SQL `query.bind(value)`
therefore binds a string. Use an explicit SQL conversion such as
`CAST(? AS Decimal(12,2))` for numeric expressions.

## Verification

From this directory run

```sh
cargo test --locked
cargo test --locked --test live -- --ignored
```

The first command uses the driver's loopback HTTP mock to compare encoded
fields to independent signed integers, including the client's `Int256`.
The [RowBinary tests](tests/rowbinary.rs) also compare both directions
against literal bytes for all four widths, signed zero and SQL NULL.
They reject the first out-of-range coefficients ±10^76, invalid null
tags and truncated input.

The second command requires `NUMKIT_CLICKHOUSE_URL` pointing to a single
ClickHouse HTTP endpoint with temporary-table privileges. Set
`NUMKIT_CLICKHOUSE_USER` and `NUMKIT_CLICKHOUSE_PASSWORD` if needed.
The test uses temporary tables in a dedicated session, checks all four
widths and compares against server-formatted decimals. It was tested on
ClickHouse 25.8.33.6 with the 0.15.3 Rust client.
