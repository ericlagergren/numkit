//! Measure whole nullable columns, including allocation and destruction.
use std::{hint::black_box, time::Instant};

use arrow_array::{
    Array,
    types::{Decimal32Type, Decimal64Type, Decimal128Type, Decimal256Type, DecimalType},
};
use num_traits::{FromBytes, ToBytes};
use numkit::Scaled256;
use numkit_arrow::{Error, decode, encode};

const ROWS: usize = 16_384;
const REPEATS: usize = 64;

fn measure<T>(
    label: &str,
    bytes: usize,
    mut convert: impl FnMut() -> Result<T, Error>,
) -> Result<(), Error> {
    let start = Instant::now();
    for _ in 0..REPEATS {
        drop(black_box(convert()?));
    }
    let micros = start.elapsed().as_secs_f64() * 1e6 / REPEATS as f64;
    println!("  {label} {micros:8.1} us/column  {bytes:7} output buffer bytes");
    Ok(())
}

fn column<D: DecimalType<Native: ToBytes + FromBytes<Bytes: Default + Sized>>>(
    input: &[Option<Scaled256>],
) -> Result<(), Error> {
    let array = encode::<D>(input, D::MAX_PRECISION, 2)?;
    let output = decode(&array)?;
    assert_eq!(output, input);
    println!(
        "{}  {} rows  {} nulls",
        array.data_type(),
        array.len(),
        array.null_count()
    );
    measure("encode", array.get_buffer_memory_size(), || {
        encode::<D>(black_box(input), D::MAX_PRECISION, 2)
    })?;
    measure(
        "decode",
        output.capacity() * size_of::<Option<Scaled256>>(),
        || decode(black_box(&array)),
    )
}

fn main() -> Result<(), Error> {
    let rows = (0..ROWS)
        .map(|i| (i % 11 != 0).then(|| Scaled256::from_i128(10 * (i as i128 - 8192), 3)))
        .collect::<Vec<_>>();
    column::<Decimal32Type>(&rows)?;
    column::<Decimal64Type>(&rows)?;
    column::<Decimal128Type>(&rows)?;
    column::<Decimal256Type>(&rows)
}
