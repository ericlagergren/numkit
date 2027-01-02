//! Round-trip NUMERIC through three independent drivers. No schema changes.
use diesel::{Connection as _, PgConnection, RunQueryDsl, sql_query, sql_types::Numeric};
use numkit::{Bid64, Decimal, Fixed64};
use postgres::{Client, NoTls};
use sqlx::{Connection as _, PgConnection as Sqlx};

#[derive(diesel::QueryableByName)]
struct Amount {
    #[diesel(sql_type = Numeric)]
    n: Decimal,
}

const ECHO: &str = "SELECT $1::numeric AS n";
const ROUND: &str = "SELECT (-1.235)::numeric(8,2) AS n";

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let url = std::env::var("DATABASE_URL")?;
    let mut pg = Client::connect(&url, NoTls)?;
    let mut diesel = PgConnection::establish(&url)?;
    let rt = tokio::runtime::Runtime::new()?;
    let mut sqlx = rt.block_on(Sqlx::connect(&url))?;
    for literal in [
        "0",
        "0.00",
        "-0.000",
        "9999.9999",
        "10000.0000",
        "-10000.00001",
        "0.000000000001",
        "1234567890123456789012345678901234567890.0001",
        "NaN",
        "Infinity",
        "-Infinity",
    ] {
        // Cast a text parameter to avoid using numkit to generate the oracle bytes.
        let oracle = pg.query_one(
            "SELECT numeric_send($1::text::numeric), ($1::text::numeric)::text",
            &[&literal],
        )?;
        let bytes: Vec<u8> = oracle.try_get(0)?;
        let text: String = oracle.try_get(1)?;
        let x: Decimal = literal.parse()?;
        assert_eq!(x.to_pg_numeric()?, bytes, "{literal}");
        let a: Decimal = pg.query_one(ECHO, &[&x])?.try_get(0)?;
        let b = sql_query(ECHO)
            .bind::<Numeric, _>(&x)
            .get_result::<Amount>(&mut diesel)?
            .n;
        let c: Decimal = rt.block_on(sqlx::query_scalar(ECHO).bind(&x).fetch_one(&mut sqlx))?;
        for n in [a, b, c] {
            assert_eq!(n.to_pg_numeric()?, bytes, "{literal}");
            assert_eq!(n.to_string(), text.parse::<Decimal>()?.to_string());
        }
    }
    let expected = Fixed64::<2>::from_raw(-124);
    let a: Fixed64<2> = pg.query_one(ROUND, &[])?.try_get(0)?;
    let b = sql_query(ROUND).get_result::<Amount>(&mut diesel)?.n;
    let c: Fixed64<2> = rt.block_on(sqlx::query_scalar(ROUND).fetch_one(&mut sqlx))?;
    assert_eq!([a, c], [expected; 2]);
    assert_eq!(b.to_string(), "-1.24");
    let array = vec![Some(expected), None, Some(Fixed64::<2>::ZERO)];
    let result: Vec<Option<Fixed64<2>>> = pg
        .query_one("SELECT $1::numeric[]", &[&array])?
        .try_get(0)?;
    assert_eq!(result, array);
    let result: Vec<Option<Fixed64<2>>> = rt.block_on(
        sqlx::query_scalar("SELECT $1::numeric[]")
            .bind(&array)
            .fetch_one(&mut sqlx),
    )?;
    assert_eq!(result, array);
    let row = pg.query_one("SELECT 0.001::numeric, 'NaN'::numeric", &[])?;
    assert!(row.try_get::<_, Fixed64<2>>(0).is_err());
    assert!(row.try_get::<_, Fixed64<2>>(1).is_err());
    assert!(row.try_get::<_, Bid64>(1)?.is_nan());
    println!("NUMERIC checks passed for postgres-types, Diesel and SQLx");
    Ok(())
}
