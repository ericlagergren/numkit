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
async fn literal_row_bytes() -> Result<(), Box<dyn std::error::Error>> {
    const OFFSET: usize = 4 + 8 + 16 + 1;

    let entries = [
        Entry {
            a: "-12.34".parse()?,
            b: "5000.000001".parse()?,
            c: "-12345678901234567890123456789012345678".parse()?,
            d: Some(format!("-0.{}", "9".repeat(76)).parse()?),
        },
        Entry {
            a: "-0.00".parse()?,
            b: "0".parse()?,
            c: "-0".parse()?,
            d: None,
        },
    ];
    // Python int.to_bytes(width, "little", signed=True) on each coefficient.
    // The mock handles single bytes, bypassing its multi-byte integer codecs.
    let mut bytes: Vec<u8> = Vec::new();
    bytes.extend([0x2e, 0xfb, 0xff, 0xff]); // -1234
    bytes.extend([0x01, 0xf2, 0x05, 0x2a, 0x01, 0x00, 0x00, 0x00]); // 5000000001
    bytes.extend([
        0xb2, 0x0c, 0xc7, 0x21, 0xaf, 0x6f, 0xb6, 0x3b, 0xec, 0xcc, 0xfd, 0x0f, 0x09, 0x4f, 0xb6,
        0xf6,
    ]);
    bytes.push(0); // Present, then 1 - 10^76
    bytes.extend([
        0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0xf0, 0x6a, 0x8e, 0x0e, 0x5a, 0x8a,
        0x88, 0x86, 0xd6, 0x9a, 0x17, 0x54, 0x4b, 0x9b, 0xf8, 0x4a, 0xea, 0x66, 0xee, 0x58, 0x33,
        0xe4, 0xe9,
    ]);
    bytes.extend([0; 4 + 8 + 16]);
    bytes.push(1); // NULL has no coefficient.

    let server = Mock::new();
    let client = Client::default().with_mock(&server);
    let record = server.add(handlers::record::<u8>());
    let mut insert = client.insert::<Entry>("entries").await?;
    for entry in &entries {
        insert.write(entry).await?;
    }
    insert.end().await?;
    assert_eq!(record.collect::<Vec<_>>().await, bytes);
    server.add(handlers::provide(bytes.clone()));
    let query = || client.query("SELECT * FROM entries");
    assert_eq!(query().fetch_all::<Entry>().await?, entries);

    // Decrement the least significant byte to reach -10^76, then try +10^76.
    bytes.truncate(OFFSET + 32);
    bytes[OFFSET] -= 1;
    let mut positive = bytes.clone();
    positive[OFFSET..].copy_from_slice(&[
        0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x10, 0x95, 0x71, 0xf1, 0xa5, 0x75,
        0x77, 0x79, 0x29, 0x65, 0xe8, 0xab, 0xb4, 0x64, 0x07, 0xb5, 0x15, 0x99, 0x11, 0xa7, 0xcc,
        0x1b, 0x16,
    ]);
    let range = numkit::ConversionError::Range.to_string();
    for invalid in [bytes, positive] {
        server.add(handlers::provide(invalid));
        let result = query().fetch_one::<Entry>().await;
        assert!(
            matches!(&result, Err(clickhouse::error::Error::Custom(message)) if message == &range),
            "{result:?}"
        );
    }
    Ok(())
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
