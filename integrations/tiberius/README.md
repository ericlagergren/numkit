# SQL Server DECIMAL and NUMERIC

This standalone package adapts numkit to Tiberius 0.13. Match
`SqlDecimal<P, S>` to a SQL Server `decimal(P,S)` or `numeric(P,S)` column.
Precision P is 1 through 38 and scale S is 0 through P. Add this package
to an application alongside Tiberius and choose the driver's TLS and
runtime features there.

```rust
use numkit::Fixed64;
use numkit_tiberius::SqlDecimal;
use tiberius::Query;

type Money = SqlDecimal<12, 2>;
let debit = Money::new(&Fixed64::<3>::from_raw(-12340))?;
let mut q = Query::new("SELECT CAST(@P1 AS decimal(12,2)), CAST(@P2 AS decimal(12,2))");
q.bind(debit);
q.bind(Money::parameter(None)?);
```

Use `row.try_get::<Money, _>(0)?` to read an `Option<Money>` from a result
row. The wrapper implements `FromSql`, `FromSqlOwned`, `ToSql` and `IntoSql`.
Use `Money::parameter(option)?` for nullable parameters. Recover the checked
value as a `Fixed128<S>` with `into_fixed()` or a `Decimal` with `to_decimal()`.

## Exact conversion

- `new` accepts a numkit decimal operand. The coefficient must have
  magnitude less than 10^P at scale S. Both signs of zero become zero.
  Conversion can add or discard trailing zeros, so -12.340 fits the
  example but -12.341 fails. Nonfinite values also fail.
- Reads accept the driver's `ColumnData::Numeric` only. The adapter checks
  the original coefficient against SQL Server's 38-digit limit before
  any rescaling. It then checks exact representability at P and S.
  Tiberius handles TDS framing and parsing before this step.
- Query parameters at scales 0 through 37 use native numeric values.
  Use an explicit `CAST` when the parameter's SQL type matters. Tiberius
  derives precision from the value, and a null parameter carries no
  declared scale. A mismatched destination column can still cause rounding.
- **At scale 38**, use `CAST(@P1 AS decimal(38,38))`. Tiberius 0.13.0 counts
  an extra integer digit for values smaller than one, which would declare
  an invalid `numeric(39,38)` parameter. The adapter binds fixed-point text
  at this scale, including a typed string null for `None`. This is a bound
  parameter with a period and 38 fractional digits. The server returns a
  native decimal after the cast. This path targets queries and statements
  with parameters. Bulk inserts have a different encoding contract.

## Verification

From this directory run

```sh
cargo test --locked
cargo test --locked --features live --test live -- --ignored
```

The first command checks driver rows and parameter representations locally.
The second needs a SQL Server ADO connection string in `NUMKIT_SQLSERVER_ADO`
and enables Tokio and native TLS. It executes only `SELECT` statements,
checking NULL, zero, both signs, 38-digit limits and scales 0, 37 and 38.
