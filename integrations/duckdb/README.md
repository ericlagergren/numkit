# DuckDB DECIMAL

Use `DuckDecimal<W,S>` to bind and read native `DECIMAL(W,S)` values.
The width W is 1 through 38 and the scale S is 0 through W.
Wrap the field in `Option` for SQL NULL.

```rust
use duckdb::Connection;
use numkit::Decimal;
use numkit_duckdb::DuckDecimal;

type Money = DuckDecimal<12, 2>;
let db = Connection::open_in_memory()?;
db.execute_batch("CREATE TABLE prices (amount DECIMAL(12,2))")?;
let price = Money::new(&Decimal::new(12340, 3))?;
db.execute("INSERT INTO prices VALUES (?)", [Some(price)])?;
let amount: Option<Money> = db.query_row("SELECT amount FROM prices", [], |r| r.get(0))?;
assert_eq!(amount.unwrap().to_string(), "12.34");
```

## Conversion and binding

- `new` requires exact conversion. It accepts redundant trailing zeros and
  converts negative zero to zero. It rejects nonfinite values, discarded
  nonzero digits and coefficients outside the declared width.
- `round_from(&value, mode)` rounds once at the column scale. A successful
  conversion returns the value and its numkit status flags. Discarding only
  fractional trailing zeros sets `ROUNDED` for nonzero values. Changing the
  numeric value also sets `INEXACT`. A carry past the width is a range error.
- `ToSql` sends the driver's native decimal with an explicit width and scale,
  even for zero. The same type works with prepared statements and appenders.
  DuckDB can still coerce parameters when the SQL expression or destination
  column uses another type. The flags describe only the Rust conversion.
- Reads require the native decimal tag and matching width and scale. This
  also applies when the value would fit a different column type. A driver
  value identified as `HUGEINT` is rejected even though some query results
  share the physical representation of `DECIMAL(38,0)`. Use explicitly
  typed columns to retain decimal metadata.
- Retrieve the native driver value with `into_native()`, the exact
  `Fixed128<S>` with `into_fixed()` or an arbitrary-precision decimal with
  `to_decimal()`.

## Native library and tests

This package uses the native decimal API in `duckdb` 1.20001.0.
It disables the driver's default build-time download. Applications can
choose how to supply DuckDB when enabling their own driver features.

The tests use an in-memory DuckDB database. The following commands assume
a directory containing the matching DuckDB 2.0.1 Linux shared library.

```sh
export DUCKDB_LIB_DIR=/path/to/duckdb
export LD_LIBRARY_PATH="$DUCKDB_LIB_DIR:${LD_LIBRARY_PATH:-}"
cargo test --locked
```

The suite checks SQL parameter types, all four width classes, nullable
appends, prepared inserts, full 38-digit coefficients, rejection of
mismatched reads and all ten rounding modes.

[Shared cases](../../crates/numkit/tests/support/database_cases.rs) check
`DECIMAL(38,2)` alongside SQLite TEXT. Native parameters and DuckDB's
text parser must produce the same signed coefficient at each limit.
Both signs of zero become `0.00`. The exact adapter rejects nonfinite
values, inexact cents and overflow before binding.
