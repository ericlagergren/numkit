//! Interleave serial and parallel batches on identical preallocated columns.
#![allow(clippy::unwrap_used, reason = "a failure here should stop the program")]

use std::{hint::black_box, time::Instant};

use numkit::{Bid64, Dpd64, Fixed64, Rounding, Status};
use numkit_rayon::ParallelBatch;
use rayon::ThreadPoolBuilder;

const CHUNK: usize = 1024;
const MODE: Rounding = Rounding::HalfEven;
const SAMPLES: usize = 11;

fn time(run: &mut impl FnMut(), repeats: usize) -> u128 {
    let start = Instant::now();
    for _ in 0..repeats {
        run();
    }
    start.elapsed().as_nanos() / repeats as u128
}

fn measure<T: Copy>(
    operation: &str,
    initial: T,
    n: usize,
    serial: impl Fn(&mut [T]),
    parallel: impl Fn(&mut [T]),
    same: impl Fn(&T, &T) -> bool,
) {
    let mut left = vec![initial; n];
    let mut right = left.clone();
    serial(&mut left);
    parallel(&mut right);
    assert!(left.iter().zip(&right).all(|(a, b)| same(a, b)));
    let mut direct = || serial(black_box(&mut left));
    let mut threaded = || parallel(black_box(&mut right));
    let repeats = (16_384 / n).max(1);
    let mut a = [0; SAMPLES];
    let mut b = [0; SAMPLES];
    for i in 0..SAMPLES {
        if i % 2 == 0 {
            a[i] = time(&mut direct, repeats);
            b[i] = time(&mut threaded, repeats);
        } else {
            b[i] = time(&mut threaded, repeats);
            a[i] = time(&mut direct, repeats);
        }
    }
    a.sort_unstable();
    b.sort_unstable();
    println!(
        "{operation},{n},{CHUNK},{repeats},{},{},{},{},{},{},{:.3}",
        a[2],
        a[5],
        a[8],
        b[2],
        b[5],
        b[8],
        a[5] as f64 / b[5] as f64,
    );
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    ThreadPoolBuilder::new().num_threads(3).build_global()?;
    println!(
        "op,rows,chunk,repeats,serial_q1_ns,serial_ns,serial_q3_ns,rayon_q1_ns,rayon_ns,rayon_q3_ns,speedup"
    );
    let a = [
        "-1.000000000000001",
        "37.25",
        "3.141592653589793",
        "-0.00004",
        "123.45",
    ];
    let b = ["1.000000000000001", "3", "1e23", "-7.891", "0.07"];
    for n in [256, 1024, 2048, 3072, 4096, 8192, 16_384, 65_536, 262_144] {
        let x: Vec<_> = (0..n)
            .map(|i| Fixed64::<2>::from_raw(i as i64 - 101))
            .collect();
        let y: Vec<_> = (0..n)
            .map(|i| Fixed64::<2>::from_raw(3 * i as i64 + 25))
            .collect();
        measure(
            "fixed64_mul",
            Fixed64::<2>::ZERO,
            n,
            |out| Fixed64::batch_mul(&x, &y, out, MODE).unwrap(),
            |out| x.par_batch_mul(&y, out, MODE, CHUNK).unwrap(),
            PartialEq::eq,
        );

        measure(
            "fixed64_div",
            Fixed64::<2>::ZERO,
            n,
            |out| Fixed64::batch_div(&x, &y, out, MODE).unwrap(),
            |out| x.par_batch_div(&y, out, MODE, CHUNK).unwrap(),
            PartialEq::eq,
        );

        let x: Vec<_> = a
            .map(|s| Bid64::parse_exact(s).unwrap())
            .into_iter()
            .cycle()
            .take(n)
            .collect();
        let y: Vec<_> = b
            .map(|s| Bid64::parse_exact(s).unwrap())
            .into_iter()
            .cycle()
            .take(n)
            .collect();
        let z = vec![Bid64::ONE; n];
        measure(
            "bid64_fma",
            (Bid64::ZERO, Status::EMPTY),
            n,
            |out| Bid64::batch_mul_add_round(&x, &y, &z, out, MODE).unwrap(),
            |out| x.par_batch_mul_add(&y, &z, out, MODE, CHUNK).unwrap(),
            |a, b| a.0.to_bits() == b.0.to_bits() && a.1 == b.1,
        );

        let x: Vec<_> = a
            .map(|s| Dpd64::parse_exact(s).unwrap())
            .into_iter()
            .cycle()
            .take(n)
            .collect();
        let y: Vec<_> = b
            .map(|s| Dpd64::parse_exact(s).unwrap())
            .into_iter()
            .cycle()
            .take(n)
            .collect();
        measure(
            "dpd64_div",
            (Dpd64::ZERO, Status::EMPTY),
            n,
            |out| Dpd64::batch_div_round(&x, &y, out, MODE).unwrap(),
            |out| x.par_batch_div(&y, out, MODE, CHUNK).unwrap(),
            |a, b| a.0.to_bits() == b.0.to_bits() && a.1 == b.1,
        );
    }
    Ok(())
}
