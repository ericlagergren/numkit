# MySQL DECIMAL

This standalone package keeps database drivers out of the core dependency
graph. Enable `sqlx` or `diesel` on `numkit-mysql` and the corresponding
MySQL runtime or connection on your application. The wrapper uses the
[allocation-backed decimal](../../crates/numkit/src/decimal/mod.rs).

```rust
use numkit::Decimal;
use numkit_mysql::MysqlDecimal;

type Money = MysqlDecimal<12, 2>;
let debit = Money::new(&Decimal::new(-1230, 2))?;
let nullable: Option<Money> = Some(debit);
```

Match P and S in `MysqlDecimal<P, S>` to the signed DECIMAL(P,S) column.
Precision is 1 through 65. Scale is 0 through 30 and cannot exceed
precision. Only exact rescaling is allowed. For example, 1.230 fits
DECIMAL(4,2) and 1.231 fails. Signed zero becomes positive and the
declared number of fractional digits is preserved. `None` maps to SQL NULL.

SQLx borrows its DECIMAL type metadata from the BigDecimal adapter.
The wrapper writes length-encoded decimal text with no exponent.
Diesel uses its MySQL Numeric type. Both decode decimal text directly
and validate the returned value against P and S. Neither path passes
through binary floating point. Neither driver sees the destination
column definition at bind time. A mismatched SQL column can still
cause server-side rounding. The wrapper checks its own declared type.

## Verification

The offline tests check the [result parser](src/lib.rs) shared by SQLx
and Diesel with zero padding, signed zero, malformed fields and exact
rescaling. The [SQLx parameter tests](tests/conversion.rs) compare the
length byte and payload for values through DECIMAL(65,30), including
the least positive DECIMAL(30,30). A null parameter has no payload.

Run from this directory. The live suite needs a MySQL database with
permission to create temporary tables. It uses one temporary table per
connection. The `live` feature additionally links the native MySQL client
for Diesel and enables Tokio and SQLx's MySQL authentication support.

```sh
cargo test --locked
cargo test --locked --features sqlx
cargo test --locked --features diesel
cargo test --locked --features live --test live -- --ignored
```

Set `NUMKIT_MYSQL_URL` in the environment before the last command.
[The CI job](../../.github/workflows/mysql.yml) uses a disposable MySQL 8.4
service. Both drivers bind nullable parameters and read DECIMAL(65,30),
including its negative limit and least nonzero unit. They also try to
decode those values into DECIMAL(5,2) to check range and scale failures.
