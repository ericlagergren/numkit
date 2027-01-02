//! Compare serial accumulators with a warm four-worker pool on the same data.
#![allow(clippy::unwrap_used, reason = "a failure here should stop the program")]

#[path = "crossover/representations.rs"]
mod representations;

use std::{hint::black_box, time::Instant};

use numkit::{
    Bid64, ExactDot, ExactHigherMoments, ExactRegression, ExactSum, ExactVariance, Population,
    Rounding, Status,
};
use numkit_rayon::{ParallelMoments, ParallelReduce};
use rayon::ThreadPoolBuilder;

const A: [&str; 5] = ["1e20", "-1e-7", "1.000000000000001", "-1e20", "1.23"];
const B: [&str; 5] = ["1.001", "4.56", "-2.000000000000003", "1.001", "7.89"];
const CHUNK: usize = 4096;
const MODE: Rounding = Rounding::HalfEven;
type Output = (Bid64, Status);

fn serial_sum(x: &[Bid64]) -> Output {
    let mut total = ExactSum::<Bid64>::new();
    for &value in x {
        total.push(value).unwrap();
    }
    total.finish_round(MODE)
}

fn serial_dot(x: &[Bid64], y: &[Bid64]) -> Output {
    let mut total = ExactDot::<Bid64>::new();
    for (&a, &b) in x.iter().zip(y) {
        total.add_product(a, b).unwrap();
    }
    total.finish_round(MODE)
}

fn serial_variance(x: &[Bid64]) -> Output {
    let mut state = ExactVariance::<Bid64>::new();
    for &a in x {
        state.push(a).unwrap();
    }
    state.variance_round(Population::Entire, MODE).unwrap()
}

fn serial_fourth(x: &[Bid64]) -> Output {
    let mut state = ExactHigherMoments::<Bid64>::new();
    for &a in x {
        state.push(a).unwrap();
    }
    state.fourth_round(MODE).unwrap()
}

fn serial_slope(x: &[Bid64], y: &[Bid64]) -> Output {
    let mut state = ExactRegression::<Bid64>::new();
    for (&a, &b) in x.iter().zip(y) {
        state.push(a, b).unwrap();
    }
    state.slope_round(MODE).unwrap()
}

fn measure(name: &str, n: usize, serial: impl Fn() -> Output, parallel: impl Fn() -> Output) {
    let expected = serial();
    let actual = parallel();
    assert_eq!(expected.0.to_bits(), actual.0.to_bits());
    assert_eq!(expected.1, actual.1);
    timings(name, n, serial, parallel);
}

fn timings<T>(name: &str, n: usize, serial: impl Fn() -> T, parallel: impl Fn() -> T) {
    let repeats = (65_536 / n).max(1);
    let batch = |run: &dyn Fn() -> T| {
        let start = Instant::now();
        for _ in 0..repeats {
            let _ = black_box(run());
        }
        start.elapsed().as_nanos() / repeats as u128
    };
    let mut left = [0; 11];
    let mut right = [0; 11];
    for i in 0..left.len() {
        if i % 2 == 0 {
            left[i] = batch(&serial);
            right[i] = batch(&parallel);
        } else {
            right[i] = batch(&parallel);
            left[i] = batch(&serial);
        }
    }
    left.sort_unstable();
    right.sort_unstable();
    println!(
        "{name},{n},{CHUNK},{},{},{}",
        left[5],
        right[5],
        left[5] as f64 / right[5] as f64
    );
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    let pool = ThreadPoolBuilder::new().num_threads(4).build()?;
    let mode = std::env::args().nth(1);
    let extended = mode.as_deref() == Some("representations");
    let check = extended && std::env::args().nth(2).as_deref() == Some("--check");
    if !check {
        println!("op,terms,chunk_size,serial_ns,parallel_ns,speedup");
    }
    if extended {
        representations::run(&pool, check);
        return Ok(());
    }
    let a = A.map(|s| s.parse::<Bid64>().unwrap());
    let b = B.map(|s| s.parse::<Bid64>().unwrap());
    let moments = mode.as_deref() == Some("moments");
    for n in [1024, 4096, 8192, 16_384, 65_536, 262_144, 1_048_576] {
        let x = a.into_iter().cycle().take(n).collect::<Vec<_>>();
        let y = b.into_iter().cycle().take(n).collect::<Vec<_>>();
        if moments {
            measure(
                "variance",
                n,
                || serial_variance(black_box(&x)),
                || {
                    pool.install(|| {
                        black_box(&x)
                            .par_exact_variance(CHUNK)
                            .unwrap()
                            .variance_round(Population::Entire, MODE)
                            .unwrap()
                    })
                },
            );
            measure(
                "fourth",
                n,
                || serial_fourth(black_box(&x)),
                || {
                    pool.install(|| {
                        black_box(&x)
                            .par_exact_higher_moments(CHUNK)
                            .unwrap()
                            .fourth_round(MODE)
                            .unwrap()
                    })
                },
            );
            measure(
                "slope",
                n,
                || serial_slope(black_box(&x), black_box(&y)),
                || {
                    pool.install(|| {
                        black_box(&x)
                            .par_exact_regression(black_box(&y), CHUNK)
                            .unwrap()
                            .slope_round(MODE)
                            .unwrap()
                    })
                },
            );
            if n >= 65_536 {
                break;
            }
            continue;
        }
        measure(
            "sum",
            n,
            || serial_sum(black_box(&x)),
            || {
                pool.install(|| {
                    black_box(&x)
                        .par_exact_sum(CHUNK)
                        .unwrap()
                        .finish_round(MODE)
                })
            },
        );
        measure(
            "dot",
            n,
            || serial_dot(black_box(&x), black_box(&y)),
            || {
                pool.install(|| {
                    black_box(&x)
                        .par_exact_dot(black_box(&y), CHUNK)
                        .unwrap()
                        .finish_round(MODE)
                })
            },
        );
    }
    Ok(())
}
