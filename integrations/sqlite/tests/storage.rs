//! Storage-class and representation checks against SQLite itself.

#[path = "../../../crates/numkit/tests/support/database_cases.rs"]
mod golden;

use numkit::{Decimal, Fixed64};
use numkit_sqlite::SqliteDecimal as D;

type Test = Result<(), Box<dyn std::error::Error>>;

const VALUES: &[&str] = &[
    "0",
    "-0.0000",
    "100.000",
    "-703.24",
    "1.2300E+99",
    "0E+52",
    "-0E-1000",
    "1E+999999999999999999",
    "1E-999999999999999999",
    "12345678901234567890123456789012345678901234567890.1234567890123456789900",
    "-Infinity",
    "Infinity",
    "-NaN123",
    "sNaN90876",
];

#[test]
fn exact_decimal_text() -> Test {
    for &(input, text, _) in golden::CASES {
        assert_eq!(input.parse::<D>()?.to_string(), text, "{input}");
    }
    assert_eq!(D::new(&Fixed64::<3>::from_raw(1240))?.to_string(), "1.240");
    for text in VALUES {
        let raw = text.parse::<Decimal>()?;
        let stored = D::new(&raw)?;
        assert!(
            raw.total_cmp(&stored.to_string().parse::<D>()?.into_decimal())
                .is_eq()
        );
    }
    for invalid in [
        "",
        "a",
        "1,000",
        "1.0.0",
        "NaN!",
        "1\0",
        "42 ",
        "--1",
        "1e99999999999999999999",
    ] {
        assert!(invalid.parse::<D>().is_err(), "{invalid}");
    }
    Ok(())
}

#[cfg(feature = "rusqlite")]
#[test]
fn rusqlite_round_trip() -> Test {
    use rusqlite::Connection;
    let db = Connection::open_in_memory()?;
    db.execute_batch("CREATE TABLE t (n TEXT) STRICT; CREATE TABLE lost (n NUMERIC);")?;
    for text in VALUES {
        let value = text.parse::<D>()?;
        db.execute("INSERT INTO t VALUES (?)", [&value])?;
        let (class, raw, decoded): (String, String, D) = db.query_row(
            "SELECT typeof(n), n, n FROM t WHERE rowid = last_insert_rowid()",
            [],
            |row| Ok((row.get(0)?, row.get(1)?, row.get(2)?)),
        )?;
        assert_eq!(class, "text");
        assert_eq!(raw, value.to_string());
        assert!(decoded.as_decimal().total_cmp(value.as_decimal()).is_eq());
    }
    let null: Option<D> = db.query_row("SELECT ?", [None::<D>], |row| row.get(0))?;
    assert!(null.is_none());
    db.execute(
        "INSERT INTO lost VALUES (?)",
        ["123.45000000000000000001".parse::<D>()?],
    )?;
    for query in [
        "SELECT n FROM lost",
        "SELECT 42",
        "SELECT 0.1",
        "SELECT x'3132'",
        "SELECT NULL",
        "SELECT 'oops'",
        "SELECT CAST(x'FF' AS TEXT)",
    ] {
        assert!(
            db.query_row(query, [], |row| row.get::<_, D>(0)).is_err(),
            "{query}"
        );
    }
    Ok(())
}

#[cfg(feature = "sqlx")]
#[tokio::test]
async fn sqlx_round_trip() -> Test {
    use sqlx::{Connection, Row, SqliteConnection};
    let mut db = SqliteConnection::connect("sqlite::memory:").await?;
    sqlx::query("CREATE TABLE t (n TEXT) STRICT")
        .execute(&mut db)
        .await?;
    for text in VALUES {
        let value = text.parse::<D>()?;
        let row = sqlx::query("INSERT INTO t VALUES (?) RETURNING typeof(n), n")
            .bind(&value)
            .fetch_one(&mut db)
            .await?;
        assert_eq!(row.try_get::<String, _>(0)?, "text");
        assert_eq!(row.try_get::<String, _>(1)?, value.to_string());
        let decoded: D = row.try_get(1)?;
        assert!(value.as_decimal().total_cmp(decoded.as_decimal()).is_eq());
    }
    let null: Option<D> = sqlx::query_scalar("SELECT ?")
        .bind(None::<D>)
        .fetch_one(&mut db)
        .await?;
    assert!(null.is_none());
    let row = sqlx::query("SELECT 42, 0.1, x'3132', NULL, 'oops', CAST(x'FF' AS TEXT)")
        .fetch_one(&mut db)
        .await?;
    for i in 0..6 {
        assert!(row.try_get::<D, _>(i).is_err());
        assert!(row.try_get_unchecked::<D, _>(i).is_err());
    }
    Ok(())
}

#[cfg(all(feature = "sqlx", feature = "rusqlite"))]
#[tokio::test]
async fn both_drivers_share_a_database() -> Test {
    use sqlx::{Connection, SqliteConnection, sqlite::SqliteConnectOptions};
    let temp = tempfile::tempdir()?;
    let file = temp.path().join("shared.db");
    let db = rusqlite::Connection::open(&file)?;
    db.execute("CREATE TABLE t (n TEXT) STRICT", [])?;
    let mut other =
        SqliteConnection::connect_with(&SqliteConnectOptions::new().filename(&file)).await?;
    for text in VALUES {
        let x = text.parse::<D>()?;
        db.execute("INSERT INTO t VALUES (?)", [&x])?;
        let from_rusqlite: D = sqlx::query_scalar("SELECT n FROM t ORDER BY rowid DESC LIMIT 1")
            .fetch_one(&mut other)
            .await?;
        assert!(from_rusqlite.as_decimal().total_cmp(x.as_decimal()).is_eq());
        sqlx::query("INSERT INTO t VALUES (?)")
            .bind(&from_rusqlite)
            .execute(&mut other)
            .await?;
        let from_sqlx: D =
            db.query_row("SELECT n FROM t ORDER BY rowid DESC LIMIT 1", [], |row| {
                row.get(0)
            })?;
        assert!(from_sqlx.as_decimal().total_cmp(x.as_decimal()).is_eq());
    }
    other.close().await?;
    Ok(())
}

#[cfg(any(feature = "rusqlite", feature = "sqlx"))]
const CREATE_SAMPLES: &str = "CREATE TABLE samples (bound TEXT, external TEXT) STRICT";
#[cfg(any(feature = "rusqlite", feature = "sqlx"))]
const INSERT_SAMPLE: &str = "INSERT INTO samples VALUES (?, CAST(? AS TEXT))
                             RETURNING CAST(bound AS BLOB), external";
#[cfg(any(feature = "rusqlite", feature = "sqlx"))]
const INVALID_TEXT: &[&[u8]] = &[b"1\0", b"12\0.30", b"\xff", b"1e+", b"-sNaN!"];

#[cfg(feature = "rusqlite")]
#[test]
fn rusqlite_golden_text() -> Test {
    let db = rusqlite::Connection::open_in_memory()?;
    db.execute_batch(CREATE_SAMPLES)?;
    let mut insert = db.prepare(INSERT_SAMPLE)?;
    for &(input, text, _) in golden::CASES {
        let value: D = input.parse()?;
        let (bytes, decoded): (Vec<u8>, D) = insert
            .query_row(rusqlite::params![&value, text.as_bytes()], |r| {
                Ok((r.get(0)?, r.get(1)?))
            })?;
        assert_eq!(bytes, text.as_bytes(), "{input}");
        assert!(
            decoded.as_decimal().total_cmp(value.as_decimal()).is_eq(),
            "{input}"
        );
    }
    for &bytes in INVALID_TEXT {
        let result = db.query_row("SELECT CAST(? AS TEXT)", [bytes], |r| r.get::<_, D>(0));
        let rejected = match result {
            Err(rusqlite::Error::Utf8Error(..)) => str::from_utf8(bytes).is_err(),
            Err(rusqlite::Error::FromSqlConversionFailure(..)) => str::from_utf8(bytes).is_ok(),
            _ => false,
        };
        assert!(rejected, "{bytes:?}: {result:?}");
    }
    Ok(())
}

#[cfg(feature = "sqlx")]
#[tokio::test]
async fn sqlx_golden_text() -> Test {
    use sqlx::{Connection, SqliteConnection};
    let mut db = SqliteConnection::connect("sqlite::memory:").await?;
    sqlx::query(CREATE_SAMPLES).execute(&mut db).await?;
    for &(input, text, _) in golden::CASES {
        let value: D = input.parse()?;
        let (bytes, decoded): (Vec<u8>, D) = sqlx::query_as(INSERT_SAMPLE)
            .bind(&value)
            .bind(text.as_bytes())
            .fetch_one(&mut db)
            .await?;
        assert_eq!(bytes, text.as_bytes(), "{input}");
        assert!(
            decoded.as_decimal().total_cmp(value.as_decimal()).is_eq(),
            "{input}"
        );
    }
    for &bytes in INVALID_TEXT {
        let row = sqlx::query_scalar::<_, D>("SELECT CAST(? AS TEXT)")
            .bind(bytes)
            .fetch_one(&mut db)
            .await;
        assert!(
            matches!(row, Err(sqlx::Error::ColumnDecode { .. })),
            "{bytes:?}: {row:?}"
        );
    }
    Ok(())
}
