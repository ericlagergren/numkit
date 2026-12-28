//! Settle four price/quantity pairs with different instrument precisions.
use std::{hint::black_box, time::Instant};

use numkit::{ConversionError, Rounding::HalfEven, UFixed128, UScaled128 as U};

type Trade = (U, U, i32);

const TRADES: [Trade; 4] = [
    (U::new(2345568, 0), U::new(18230, 2), 2),
    (U::new(3125, 3), U::new(420, 2), 2),
    (U::new(u128::MAX - 16, 18), U::new(674292703919, 10), 2),
    (U::new(188314979271, 9), U::new(104075003847, 9), 6),
];

/// Equivalent compile-time specializations for exactly these four schemas.
fn fixed<const Q: i16, const P: i16, const OUT: i16>(
    q: u128,
    p: u128,
) -> Result<u128, ConversionError> {
    let q = UFixed128::<Q>::from_raw(q);
    let p = UFixed128::<P>::from_raw(p);
    q.checked_mul_to::<P, OUT>(p, HalfEven).map(UFixed128::raw)
}

fn dispatch((q, p, s): Trade) -> Result<u128, ConversionError> {
    let (x, y) = (q.coefficient(), p.coefficient());
    match (q.scale(), p.scale(), s) {
        (0, 2, 2) => fixed::<0, 2, 2>(x, y),
        (3, 2, 2) => fixed::<3, 2, 2>(x, y),
        (18, 10, 2) => fixed::<18, 10, 2>(x, y),
        (9, 9, 6) => fixed::<9, 9, 6>(x, y),
        _ => Err(ConversionError::Invalid),
    }
}

fn runtime((q, p, s): Trade) -> Result<u128, ConversionError> {
    q.checked_mul_to(p, s, HalfEven).map(U::coefficient)
}

fn time(op: impl Fn(Trade) -> Result<u128, ConversionError>) -> f64 {
    const PASSES: usize = 5_000;
    let start = Instant::now();
    for _ in 0..PASSES {
        for trade in black_box(TRADES) {
            let _ = black_box(op(trade));
        }
    }
    start.elapsed().as_secs_f64() * 1e9 / (PASSES * TRADES.len()) as f64
}

fn main() -> Result<(), ConversionError> {
    for (trade, expected) in
        TRADES
            .into_iter()
            .zip([42759704640, 1312, 2294499172870768790257281, 19598882192])
    {
        assert_eq!(dispatch(trade)?, expected);
        assert_eq!(runtime(trade)?, expected);
    }
    let _ = (time(dispatch), time(runtime));
    println!("trial,dispatch_ns,runtime_ns");
    for i in 0..20 {
        let (a, b) = if i % 2 == 0 {
            (time(dispatch), time(runtime))
        } else {
            let b = time(runtime);
            (time(dispatch), b)
        };
        println!("{i},{a:.3},{b:.3}");
    }
    Ok(())
}
