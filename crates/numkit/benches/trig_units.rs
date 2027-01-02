//! Full-turn conversions below and above the former workspace caps.

use std::{hint::black_box, time::Instant};

use numkit::{Context, Decimal, Status};

/// Report the median of seven elapsed batches in nanoseconds per operation.
fn measure(name: &str, p: usize, iterations: usize, mut f: impl FnMut() -> (Decimal, Status)) {
    let (result, flags) = black_box(f());
    if result.is_nan() && flags == Status::INSUFFICIENT_STORAGE {
        println!("{name},{p},{iterations},unsupported");
        return;
    }
    assert!(result.is_finite());
    assert_eq!(flags, Status::ROUNDED | Status::INEXACT);

    let mut samples = [0; 7];
    for sample in &mut samples {
        let start = Instant::now();
        for _ in 0..iterations {
            let _ = black_box(f());
        }
        *sample = start.elapsed().as_nanos() / iterations as u128;
    }
    samples.sort_unstable();
    println!("{name},{p},{iterations},{}", samples[samples.len() / 2]);
}

fn main() -> Result<(), numkit::InvalidContext> {
    let ordinary = Decimal::from(2);
    let near_pole = Decimal::from(90) - Decimal::new(1, 100_000);
    let tiny = -Decimal::new(1, 100_100);
    println!("operation,context_digits,iterations,median_ns");
    let mut cx = Context::new(24)?;
    measure("sin_u_ordinary", 24, 100, || {
        let result = cx.sin_u(black_box(&ordinary), 7);
        (result, cx.clear_status())
    });
    measure("atan_u_ordinary", 24, 100, || {
        let result = cx.atan_u(black_box(&ordinary), 360);
        (result, cx.clear_status())
    });
    measure("tan_u_100000_place_residue", 24, 4, || {
        let result = cx.tan_u(black_box(&near_pole), 360);
        (result, cx.clear_status())
    });
    let p = 100_000;
    let mut cx = Context::new(p)?;
    measure("acos_u_near_axis", p, 10, || {
        let result = cx.acos_u(black_box(&tiny), 360);
        (result, cx.clear_status())
    });
    Ok(())
}
