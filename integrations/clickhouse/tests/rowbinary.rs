//! Exercise the official client's binary row reader and writer over loopback.
use clickhouse::{
    Client, Row,
    test::{Mock, handlers},
    types::Int256,
};
use numkit::Numeric;
use numkit_clickhouse::ClickHouseDecimal;
use serde::{Deserialize, Serialize};

#[derive(Debug, PartialEq, Eq, Row, Serialize, Deserialize)]
struct Entry {
    a: ClickHouseDecimal<9, 2>,
    b: ClickHouseDecimal<10, 6>,
    c: ClickHouseDecimal<38, 0>,
    d: Option<ClickHouseDecimal<76, 76>>,
}

#[derive(Debug, Row, Serialize, Deserialize)]
struct Raw {
    a: i32,
    b: i64,
    c: i128,
    d: Option<Int256>,
}

#[tokio::test]
async fn independent_signed_coefficients() -> Result<(), Box<dyn std::error::Error>> {
    let server = Mock::new();
    let client = Client::default().with_mock(&server);
    let record = server.add(handlers::record::<Raw>());
    let values = [
        Some(Numeric::<76, 76>::MAX),
        Some(Numeric::MIN),
        Some(Numeric::ZERO),
        None,
    ];
    let entries = values.map(|d| Entry {
        a: "-9999999.99".parse().unwrap(),
        b: "9999.999999".parse().unwrap(),
        c: Numeric::<38, 0>::MIN.try_into().unwrap(),
        d: d.map(|n| n.try_into().unwrap()),
    });
    let mut insert = client.insert::<Entry>("entries").await?;
    for entry in &entries {
        insert.write(entry).await?;
    }
    insert.end().await?;
    let raw: Vec<Raw> = record.collect().await;
    assert_eq!(raw.len(), 4);
    let digits = "9".repeat(76);
    let negative = format!("-{digits}");
    for (item, expected) in
        raw.iter()
            .zip([Some(digits.as_str()), Some(&negative), Some("0"), None])
    {
        assert_eq!(item.a, -999_999_999);
        assert_eq!(item.b, 9_999_999_999);
        assert_eq!(item.c, 1 - 10_i128.pow(38));
        assert_eq!(item.d.map(|x| x.to_string()).as_deref(), expected);
    }
    server.add(handlers::provide(raw));
    let actual = client
        .query("SELECT * FROM entries")
        .fetch_all::<Entry>()
        .await?;
    assert_eq!(actual, entries);
    Ok(())
}

#[tokio::test]
async fn reject_bad_coefficients_and_nullable_tags() {
    let server = Mock::new();
    let client = Client::default().with_mock(&server);
    for raw in [
        Raw {
            a: i32::MIN,
            b: 0,
            c: 0,
            d: None,
        },
        Raw {
            a: 0,
            b: 10_000_000_000,
            c: 0,
            d: None,
        },
        Raw {
            a: 0,
            b: 0,
            c: i128::MAX,
            d: None,
        },
        Raw {
            a: 0,
            b: 0,
            c: 0,
            d: Some(Int256::MIN),
        },
    ] {
        server.add(handlers::provide([raw]));
        assert!(
            client
                .query("SELECT * FROM entries")
                .fetch_one::<Entry>()
                .await
                .is_err()
        );
    }
    // A nullable field begins with 0 for a value or 1 for NULL.
    server.add(handlers::provide([(0i32, 0i64, 0i128, 2u8)]));
    assert!(
        client
            .query("SELECT * FROM entries")
            .fetch_one::<Entry>()
            .await
            .is_err()
    );
    server.add(handlers::provide([(0i32, 0i64, 0i128, 0u8, 1i64)]));
    assert!(
        client
            .query("SELECT * FROM entries")
            .fetch_one::<Entry>()
            .await
            .is_err()
    );
}
