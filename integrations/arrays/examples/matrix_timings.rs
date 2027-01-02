//! Local crossover measurements. Build and run with `--release`.
#![allow(clippy::unwrap_used, reason = "a failure here should stop the program")]
use std::{hint::black_box, time::Instant};

use ndarray::Array2;
use numkit::{Fixed32, Rational, Rounding};
use numkit_arrays::{CheckedGemm, CheckedMatMul, ParallelGemm, ParallelMatMul};

type T = Fixed32<1>;

fn timed<U>(repeats: usize, compute: &impl Fn() -> U) -> f64 {
    let start = Instant::now();
    for _ in 0..repeats {
        black_box(compute());
    }
    start.elapsed().as_secs_f64() * 1e6 / repeats as f64
}

fn compare<U: std::fmt::Debug + PartialEq>(
    operation: &str,
    n: usize,
    repeats: usize,
    serial: impl Fn() -> U,
    parallel: impl Fn() -> U,
) {
    assert_eq!(serial(), parallel());
    let mut s = [0.; 7];
    let mut p = [0.; 7];
    for i in 0..7 {
        if i % 2 == 0 {
            s[i] = timed(repeats, &serial);
            p[i] = timed(repeats, &parallel);
        } else {
            p[i] = timed(repeats, &parallel);
            s[i] = timed(repeats, &serial);
        }
    }
    s.sort_by(f64::total_cmp);
    p.sort_by(f64::total_cmp);
    println!(
        "{operation},{n},{},{repeats},{:.3},{:.3},{:.3},{:.3},{:.3},{:.3}",
        rayon::current_num_threads(),
        s[0],
        s[3],
        s[6],
        p[0],
        p[3],
        p[6],
    );
}

fn measure() {
    let alpha = Rational::new(2, 3).unwrap();
    let beta = Rational::new(-3, 5).unwrap();
    for n in [2usize, 4, 8, 16, 32, 64] {
        let a = Array2::from_shape_fn((n, n), |(i, k)| {
            T::from_raw(((29 * i + 17 * k + 3) % 199) as i32 - 99)
        });
        let b = Array2::from_shape_fn((n, n), |(k, j)| {
            T::from_raw(((19 * k + 23 * j + 2) % 101) as i32 - 50)
        });
        compare(
            "matmul",
            n,
            (16384 / n.pow(3)).clamp(1, 512),
            || {
                a.checked_matmul(&b, |dot| dot.finish_round::<1>(Rounding::HalfEven))
                    .unwrap()
            },
            || {
                a.par_checked_matmul(&b, |dot| dot.finish_round::<1>(Rounding::HalfEven))
                    .unwrap()
            },
        );
        if n <= 16 {
            compare(
                "gemm",
                n,
                (512 / n.pow(3)).max(1),
                || a.checked_gemm(&alpha, &b, &beta, &a, Ok).unwrap(),
                || a.par_checked_gemm(&alpha, &b, &beta, &a, Ok).unwrap(),
            );
        }
    }
}

fn main() {
    println!("operation,n,threads,repeats,s_min_us,s_med_us,s_max_us,p_min_us,p_med_us,p_max_us");
    for n in 1..=3 {
        let pool = rayon::ThreadPoolBuilder::new()
            .num_threads(n)
            .build()
            .unwrap();
        pool.install(measure);
    }
}
