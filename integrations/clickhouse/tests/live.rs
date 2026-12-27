//! Temporary-table round trips with the official client and a live ClickHouse server.
use std::time::{SystemTime, UNIX_EPOCH};

use clickhouse::{Client, Row};
use numkit::Numeric;
use numkit_clickhouse::ClickHouseDecimal;
use serde::{Deserialize, Serialize};

#[derive(Debug, PartialEq, Eq, Row, Serialize, Deserialize)]
struct Entry {
    id: u8,
    a: ClickHouseDecimal<9, 2>,
    b: ClickHouseDecimal<10, 6>,
    c: Option<ClickHouseDecimal<38, 38>>,
}

#[derive(Debug, PartialEq, Eq, Row, Serialize, Deserialize)]
struct Wide {
    id: u8,
    value: Option<ClickHouseDecimal<76, 30>>,
}

#[tokio::test]
#[ignore = "requires NUMKIT_CLICKHOUSE_URL and temporary-table privileges"]
async fn round_trip() -> Result<(), Box<dyn std::error::Error>> {
    let now = SystemTime::now().duration_since(UNIX_EPOCH)?.as_nanos();
    let client = Client::default()
        .with_url(std::env::var("NUMKIT_CLICKHOUSE_URL")?)
        .with_user(std::env::var("NUMKIT_CLICKHOUSE_USER").unwrap_or_else(|_| "default".into()))
        .with_password(std::env::var("NUMKIT_CLICKHOUSE_PASSWORD").unwrap_or_default())
        .with_setting("session_id", format!("numkit_{}_{now}", std::process::id()));
    client.query("CREATE TEMPORARY TABLE amounts (id UInt8, a Decimal32(2), b Decimal(10,6), c Nullable(Decimal128(38)))").execute().await?;
    let entries = [
        Entry {
            id: 0,
            a: "-9999999.99".parse()?,
            b: "9999.999999".parse()?,
            c: Some(Numeric::<38, 38>::MAX.try_into()?),
        },
        Entry {
            id: 1,
            a: "0.01".parse()?,
            b: "-0.000001".parse()?,
            c: None,
        },
    ];
    let mut insert = client.insert::<Entry>("amounts").await?;
    for entry in &entries {
        insert.write(entry).await?;
    }
    insert.end().await?;
    let actual = client
        .query("SELECT * FROM amounts ORDER BY id")
        .fetch_all::<Entry>()
        .await?;
    assert_eq!(actual, entries);
    let expected = client
        .query("SELECT toString(a), toString(b), toString(c) FROM amounts WHERE id=0")
        .fetch_one::<(String, String, Option<String>)>()
        .await?;
    assert_eq!(
        expected,
        (
            "-9999999.99".to_string(),
            "9999.999999".to_string(),
            Some(format!("0.{}", "9".repeat(38)))
        )
    );
    let as_text = client
        .query("SELECT toString(?)")
        .bind(entries[0].a)
        .fetch_one::<String>()
        .await?;
    assert_eq!(as_text, "-9999999.99");

    // Restrict unvalidated RowBinary to this exact two-column schema.
    client
        .query("CREATE TEMPORARY TABLE wide (id UInt8, value Nullable(Decimal256(30)))")
        .execute()
        .await?;
    let values = [
        Wide {
            id: 0,
            value: Some(Numeric::<76, 30>::MIN.try_into()?),
        },
        Wide {
            id: 1,
            value: Some(Numeric::<76, 30>::MAX.try_into()?),
        },
        Wide { id: 2, value: None },
    ];
    let raw = client.clone().with_validation(false);
    let mut insert = raw.insert::<Wide>("wide").await?;
    for row in &values {
        insert.write(row).await?;
    }
    insert.end().await?;
    let actual = raw
        .query("SELECT id, value FROM wide ORDER BY id")
        .fetch_all::<Wide>()
        .await?;
    assert_eq!(actual, values);
    let expected = client
        .query("SELECT toString(value) FROM wide ORDER BY id")
        .fetch_all::<Option<String>>()
        .await?;
    let digits = format!("{}.{}", "9".repeat(46), "9".repeat(30));
    assert_eq!(expected, [Some(format!("-{digits}")), Some(digits), None]);
    Ok(())
}
