//! Run the actual TDS parameter and result codecs on a SQL Server connection.
#![cfg(feature = "live")]

use numkit::Decimal;
use numkit_tiberius::SqlDecimal;
use tiberius::{Client, Config, Query};
use tokio::{net::TcpStream, test};
use tokio_util::compat::TokioAsyncWriteCompatExt;

type Whole = SqlDecimal<38, 0>;
type Amount = SqlDecimal<38, 37>;
type Fraction = SqlDecimal<38, 38>;

#[test(flavor = "current_thread")]
#[ignore = "requires NUMKIT_SQLSERVER_ADO"]
async fn round_trip() -> Result<(), Box<dyn std::error::Error>> {
    let config = Config::from_ado_string(&std::env::var("NUMKIT_SQLSERVER_ADO")?)?;
    let tcp = TcpStream::connect(config.get_addr()).await?;
    let mut client = Client::connect(config, tcp.compat_write()).await?;
    const MAX: i128 = 10_i128.pow(38) - 1;
    for raw in [None, Some(0), Some(-1), Some(1), Some(MAX), Some(-MAX)] {
        let whole = raw.map(|n| Whole::new(&Decimal::new(n, 0))).transpose()?;
        let amount = raw.map(|n| Amount::new(&Decimal::new(n, 37))).transpose()?;
        let fraction = raw
            .map(|n| Fraction::new(&Decimal::new(n, 38)))
            .transpose()?;
        let mut query = Query::new(
            "SELECT CAST(@P1 AS decimal(38,0)), CAST(@P2 AS numeric(38,37)), CAST(@P3 AS decimal(38,38))",
        );
        query.bind(Whole::parameter(whole)?);
        query.bind(Amount::parameter(amount)?);
        query.bind(Fraction::parameter(fraction)?);
        let row = query.query(&mut client).await?.into_row().await?.unwrap();
        assert_eq!(row.try_get::<Whole, _>(0)?, whole);
        assert_eq!(row.try_get::<Amount, _>(1)?, amount);
        assert_eq!(row.try_get::<Fraction, _>(2)?, fraction);
        if raw.is_some_and(|n| n != 0) {
            assert!(row.try_get::<Whole, _>(2).is_err());
        }
    }
    Ok(())
}
