//! SELECT-only checks requiring a configured Oracle client and test endpoint.
use numkit::Decimal;
use numkit_oracle::OracleNumber;
use oracle::Connection;

#[test]
#[ignore = "requires Oracle Client and NUMKIT_ORACLE_CONNECT, NUMKIT_ORACLE_USER, NUMKIT_ORACLE_PASSWORD"]
fn bind_and_read() -> Result<(), Box<dyn std::error::Error>> {
    type Large = OracleNumber<38, -84>;
    type Small = OracleNumber<38, 127>;
    type Whole = OracleNumber<9, 0>;
    const MAX: i128 = 10_i128.pow(38) - 1;
    let db = Connection::connect(
        std::env::var("NUMKIT_ORACLE_USER")?,
        std::env::var("NUMKIT_ORACLE_PASSWORD")?,
        std::env::var("NUMKIT_ORACLE_CONNECT")?,
    )?;
    let sql = "SELECT CAST(:1 AS NUMBER(38,-84)), CAST(:2 AS NUMBER(38,127)), CAST(:3 AS NUMBER(9,0)) FROM dual";
    for raw in [None, Some(0), Some(1), Some(-1), Some(MAX), Some(-MAX)] {
        let large = raw.map(|n| Large::new(&Decimal::new(n, -84))).transpose()?;
        let small = raw.map(|n| Small::new(&Decimal::new(n, 127))).transpose()?;
        let whole = raw
            .map(|n| Whole::new(&Decimal::new(n.signum(), 0)))
            .transpose()?;
        let row = db.query_row(sql, &[&large, &small, &whole])?;
        assert_eq!(row.get::<_, Option<Large>>(0)?, large);
        assert_eq!(row.get::<_, Option<Small>>(1)?, small);
        assert_eq!(row.get::<_, Option<Whole>>(2)?, whole);
    }
    Ok(())
}
