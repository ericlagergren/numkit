# Exact decimal text for SQLite

`numkit-sqlite` provides `SqliteDecimal` with independent `rusqlite` and
`sqlx` features. The adapter writes SQLite **TEXT** using numkit's exact
decimal display and reads the [decimal syntax](../../SUPPORT.md) without
a rounding context.

Declare a TEXT column. A column declared DECIMAL or NUMERIC can turn
`123.45000000000000000001` into a binary float at insertion. SQLite can
also rewrite numeric inputs to text in a TEXT column. Bind the wrapper
directly at every writer. Once another writer has discarded digits, a
reader cannot recover them.

```rust
use numkit::Fixed64;
use numkit_sqlite::SqliteDecimal;
use rusqlite::Connection;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let db = Connection::open_in_memory()?;
    db.execute("CREATE TABLE ledger (amount TEXT NOT NULL) STRICT", [])?;
    let x = SqliteDecimal::new(&Fixed64::<3>::from_raw(1240))?;
    db.execute("INSERT INTO ledger VALUES (?)", [&x])?;
    let y: SqliteDecimal = db.query_row("SELECT amount FROM ledger", [], |r| r.get(0))?;
    assert_eq!(y.to_string(), "1.240");
    Ok(())
}
```

For a SQLx SQLite connection the same wrapper works with bound parameters
and typed reads.

```rust
use numkit_sqlite::SqliteDecimal;
use sqlx::SqliteConnection;

async fn example(db: &mut SqliteConnection) -> Result<(), Box<dyn std::error::Error>> {
    let x: SqliteDecimal = "-0.000".parse()?;
    let y: SqliteDecimal = sqlx::query_scalar("SELECT ?").bind(&x).fetch_one(db).await?;
    assert!(x.as_decimal().total_cmp(y.as_decimal()).is_eq());
    Ok(())
}
```

## Storage contract

- The decimal coefficient, exponent and sign survive a round trip,
  including signed zeros, trailing zeros, infinities and NaN payloads.
  A signaling NaN remains signaling. Text spelling can change. Use
  `Decimal::total_cmp` to check representations.
- Both drivers reject INTEGER, REAL, BLOB, invalid UTF-8 and malformed
  decimals. Use `Option<SqliteDecimal>` for SQL NULL.
- The text reader accepts at most `MAX_PRECISION + 32` bytes, allowing
  for punctuation, sign and exponent. The coefficient or NaN payload
  must fit `MAX_PRECISION` digits. Apply additional application limits
  when appropriate. The database or driver may already have buffered
  the full field.
- SQLite orders these values as text. Distinct scales can compare
  unequal. Use numkit for numeric sorting, aggregation and arithmetic.
  SQLite's numeric casts and built-in arithmetic can round the values.

## Checks

The [tests](tests/storage.rs) run each driver against SQLite in memory
and cross-read both directions in a temporary shared database. The two
driver versions in the lockfile use a single bundled SQLite library.
[Shared cases](../../crates/numkit/tests/support/database_cases.rs) compare
stored UTF-8 bytes against literal expectations and read a separate TEXT
column supplied as bytes. For example, `-0.0000` keeps its sign and scale,
and `NaN0007` becomes `NaN7`. Both readers reject embedded NULs and
invalid UTF-8.

```sh
cargo test --locked
cargo test --locked --features rusqlite
cargo test --locked --features sqlx
cargo test --locked --all-features
```
