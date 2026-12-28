//! Interleaved timings of the same conversions at two binary word widths.
//! Both paths use the same numerical inputs and half-even rounding.

use std::{hint::black_box, time::Instant};

use numkit::{
    Bid128, Decimal,
    Rounding::HalfEven,
    binary_fixed::{Q64, Q128},
};

/// Measure each return value, including the conversion status or error.
fn measure<T>(mut operation: impl FnMut() -> T) -> f64 {
    const REPEATS: usize = 20_000;
    let start = Instant::now();
    for _ in 0..REPEATS {
        let _ = black_box(operation());
    }
    start.elapsed().as_secs_f64() * 1e9 / REPEATS as f64
}

/// Warm both paths, then alternate the execution order for each pair.
fn compare<A, B>(label: &str, mut short: impl FnMut() -> A, mut wide: impl FnMut() -> B) {
    let _ = measure(&mut short);
    let _ = measure(&mut wide);
    for trial in 0..20 {
        let (ns64, ns128) = if trial % 2 == 0 {
            (measure(&mut short), measure(&mut wide))
        } else {
            let second = measure(&mut wide);
            (measure(&mut short), second)
        };
        println!("{label},{trial},{ns64:.3},{ns128:.3}");
    }
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    // A nonbinary fraction exercises rounding. Both widths have F = 32.
    let bid = Bid128::parse_exact("12345.67890123456789")?;
    let dec: Decimal = "12345.67890123456789".parse()?;
    let short = bid.to_q64_round::<32>(HalfEven)?.0;
    let wide = bid.to_q128_round::<32>(HalfEven)?.0;
    assert_eq!(Q128::from(short), wide);
    assert_eq!(
        Bid128::from_q64_round(short, HalfEven)?,
        Bid128::from_q128_round(wide, HalfEven)?
    );
    assert_eq!(Decimal::from(short), Decimal::from(wide));
    println!("case,trial,q64_ns,q128_ns");
    compare(
        "bid_in",
        || black_box(bid).to_q64_round::<32>(HalfEven),
        || black_box(bid).to_q128_round::<32>(HalfEven),
    );
    compare(
        "bid_out",
        || Bid128::from_q64_round(black_box(short), HalfEven),
        || Bid128::from_q128_round(black_box(wide), HalfEven),
    );
    compare(
        "decimal_in",
        || black_box(&dec).to_q64_round::<32>(HalfEven),
        || black_box(&dec).to_q128_round::<32>(HalfEven),
    );
    compare(
        "decimal_out",
        || Decimal::from(black_box(short)),
        || Decimal::from(black_box(wide)),
    );

    // Both formats represent the same odd multiple of 2^-64.
    let small = Q64::<64>::from_raw((1 << 62) + 1);
    let large = Q128::from(small);
    let long: Decimal = format!("0.25{}1", "0".repeat(1000)).parse()?;
    assert_eq!(long.to_q64_round::<64>(HalfEven)?.0.raw(), 1 << 62);
    assert_eq!(long.to_q128_round::<64>(HalfEven)?.0.raw(), 1 << 62);
    compare(
        "long_in",
        || black_box(&long).to_q64_round::<64>(HalfEven),
        || black_box(&long).to_q128_round::<64>(HalfEven),
    );
    compare(
        "fraction_out",
        || Bid128::from_q64_round(black_box(small), HalfEven),
        || Bid128::from_q128_round(black_box(large), HalfEven),
    );
    Ok(())
}
