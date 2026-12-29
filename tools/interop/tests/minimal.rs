//! Exercise one NUMERIC driver at a time without connecting to PostgreSQL.
#![cfg(any(feature = "postgres-types", feature = "diesel", feature = "sqlx"))]

use numkit::Fixed64;

const PRICE: Fixed64<2> = Fixed64::from_raw(-1234);

// NUMERIC -12.34 consists of two base-10,000 digits, 12 and 3400.
#[cfg(any(feature = "postgres-types", feature = "sqlx"))]
const FIELD: &[u8] = &[0, 2, 0, 0, 0x40, 0, 0, 2, 0, 12, 0x0d, 0x48];

#[cfg(feature = "postgres-types")]
#[test]
fn postgres_numeric_field() {
    use bytes::BytesMut;
    use postgres_types::{FromSql, IsNull, ToSql, Type};

    let mut bytes = BytesMut::new();
    let null = PRICE.to_sql_checked(&Type::NUMERIC, &mut bytes).unwrap();
    assert!(matches!(null, IsNull::No));
    assert_eq!(&bytes[..], FIELD);
    assert_eq!(
        Fixed64::<2>::from_sql(&Type::NUMERIC, FIELD).unwrap(),
        PRICE
    );
    assert!(Fixed64::<1>::from_sql(&Type::NUMERIC, FIELD).is_err());
}

#[cfg(feature = "diesel")]
#[test]
fn diesel_numeric_query() {
    use diesel::{
        debug_query, deserialize::FromSql, expression::IntoSql, pg::Pg, select, sql_types::Numeric,
    };

    fn readable<T: FromSql<Numeric, Pg>>() {}
    readable::<Fixed64<2>>();
    let query = select(PRICE.into_sql::<Numeric>());
    let text = debug_query::<Pg, _>(&query).to_string();
    assert!(text.starts_with("SELECT $1"), "{text}");
}

#[cfg(feature = "sqlx")]
#[test]
fn sqlx_numeric_argument() {
    use sqlx::{Decode, Encode, Postgres, Type, TypeInfo, postgres::PgArgumentBuffer};

    fn readable<T: for<'r> Decode<'r, Postgres>>() {}
    readable::<Fixed64<2>>();
    assert_eq!(
        <Fixed64<2> as Type<Postgres>>::type_info().name(),
        "NUMERIC"
    );
    let mut bytes = PgArgumentBuffer::default();
    assert!(!PRICE.encode_by_ref(&mut bytes).unwrap().is_null());
    assert_eq!(bytes.as_slice(), FIELD);
}
