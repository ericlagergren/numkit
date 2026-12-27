//! Exercise prepared statements against real DECIMAL columns on a dedicated connection.
#![cfg(feature = "live")]

use numkit::Decimal;
use numkit_mysql::MysqlDecimal;

type Money = MysqlDecimal<65, 30>;
type Cents = MysqlDecimal<5, 2>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn amounts() -> Vec<Option<Money>> {
    let max = format!("-{}.{}", "9".repeat(35), "9".repeat(30));
    [
        Some(max.parse::<Decimal>().unwrap()),
        None,
        Some(Decimal::new(1, 30)),
        Some(Decimal::from(-10)),
    ]
    .into_iter()
    .map(|v| v.map(|x| Money::new(&x).unwrap()))
    .collect()
}

#[tokio::test(flavor = "current_thread")]
#[ignore = "requires NUMKIT_MYSQL_URL"]
async fn sqlx_roundtrip() -> Test {
    use sqlx::{Connection, MySqlConnection};
    let mut c = MySqlConnection::connect(&std::env::var("NUMKIT_MYSQL_URL")?).await?;
    sqlx::query("CREATE TEMPORARY TABLE amounts (id INT AUTO_INCREMENT PRIMARY KEY, amount DECIMAL(65,30) NULL)")
        .execute(&mut c).await?;
    let rows = amounts();
    for x in &rows {
        sqlx::query("INSERT INTO amounts(amount) VALUES (?)")
            .bind(x)
            .execute(&mut c)
            .await?;
    }
    let got: Vec<Option<Money>> = sqlx::query_scalar("SELECT amount FROM amounts ORDER BY id")
        .fetch_all(&mut c)
        .await?;
    assert_eq!(got, rows);
    for id in [1i32, 3] {
        let err = sqlx::query_scalar::<_, Cents>("SELECT amount FROM amounts WHERE id=?")
            .bind(id)
            .fetch_one(&mut c)
            .await
            .unwrap_err();
        assert!(matches!(err, sqlx::Error::ColumnDecode { .. }), "{err}");
    }
    Ok(())
}

#[test]
#[ignore = "requires NUMKIT_MYSQL_URL"]
fn diesel_roundtrip() -> Test {
    use diesel::{
        Connection, RunQueryDsl,
        mysql::MysqlConnection,
        sql_query,
        sql_types::{Nullable, Numeric},
    };
    #[derive(diesel::QueryableByName)]
    struct Row {
        #[diesel(sql_type = Nullable<Numeric>)]
        amount: Option<Money>,
    }
    #[derive(diesel::QueryableByName)]
    struct Narrow {
        #[diesel(column_name = amount, sql_type = Numeric)]
        _amount: Cents,
    }
    let mut c = MysqlConnection::establish(&std::env::var("NUMKIT_MYSQL_URL")?)?;
    sql_query("CREATE TEMPORARY TABLE amounts (id INT AUTO_INCREMENT PRIMARY KEY, amount DECIMAL(65,30) NULL)")
        .execute(&mut c)?;
    let rows = amounts();
    for x in &rows {
        sql_query("INSERT INTO amounts(amount) VALUES (?)")
            .bind::<Nullable<Numeric>, _>(x)
            .execute(&mut c)?;
    }
    let got = sql_query("SELECT amount FROM amounts ORDER BY id").load::<Row>(&mut c)?;
    assert_eq!(got.into_iter().map(|r| r.amount).collect::<Vec<_>>(), rows);
    for id in [1i32, 3] {
        let result = sql_query("SELECT amount FROM amounts WHERE id=?")
            .bind::<diesel::sql_types::Integer, _>(id)
            .load::<Narrow>(&mut c);
        assert!(matches!(
            result,
            Err(diesel::result::Error::DeserializationError(_))
        ));
    }
    Ok(())
}
