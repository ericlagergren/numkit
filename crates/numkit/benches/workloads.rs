//! Offline application workloads. Use tools/kernels/run.py for paired comparisons.
#![allow(
    clippy::duplicate_mod,
    reason = "standalone example crates each declare common and feeds"
)]
#![allow(
    clippy::unwrap_used,
    reason = "an unexpected benchmark error invalidates the run"
)]

use std::{hint::black_box, time::Instant};

#[path = "../../../tools/kernels/workloads.rs"]
mod workloads;

fn measure<X: Copy, Y>(name: &str, xs: &[X], cycles: usize, mut f: impl FnMut(X) -> Y) {
    let mut samples = [0; 9];
    for sample in &mut samples {
        let start = Instant::now();
        for _ in 0..cycles {
            for &x in xs {
                black_box(f(black_box(x)));
            }
        }
        *sample = start.elapsed().as_nanos();
    }
    samples.sort_unstable();
    let count = cycles * xs.len();
    println!("{name},{count},{:.2}", samples[4] as f64 / count as f64);
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("workload,operations,median_ns_per_operation");
    workloads::run(false)
}
