//! Compare independent BID64 transforms on a warm three-worker pool.
#![allow(clippy::unwrap_used, reason = "a failure here should stop the program")]

use std::{hint::black_box, time::Instant};

use numkit::{Bid64, Complex, FftDirection};
use numkit_rayon::ParallelFft;
use rayon::ThreadPoolBuilder;

type Sample = Complex<Bid64>;
const ZERO: Sample = Sample::new(Bid64::ZERO, Bid64::ZERO);
const WORKERS: usize = 3;

// Keep the same immutable input, new output vector and serial kernel.
// The owned variant allocates a single reusable workspace per batch.
fn serial(
    input: &[Sample],
    n: usize,
    direction: FftDirection,
    scratch: Option<&mut [Sample]>,
) -> Vec<Sample> {
    let mut owned;
    let work = match scratch {
        Some(s) => s,
        None => {
            owned = vec![ZERO; Sample::fft_scratch_len(n).unwrap()];
            &mut owned
        }
    };
    let mut output = input.to_vec();
    for frame in output.chunks_exact_mut(n) {
        Sample::try_fft_with_scratch(frame, direction, work).unwrap();
    }
    output
}

fn timed(run: &mut impl FnMut() -> Vec<Sample>, repeats: usize) -> u128 {
    let start = Instant::now();
    for _ in 0..repeats {
        drop(black_box(run()));
    }
    start.elapsed().as_nanos() / repeats as u128
}

fn measure(n: usize, frames: usize, direction: FftDirection, reuse: bool, check: bool) {
    let inputs: Vec<_> = (0..n * frames)
        .map(|j| {
            let k = j as i64;
            Sample::new(
                Bid64::try_from(k * k % 31 - 15).unwrap(),
                Bid64::try_from((7 * k) % 11 - 5).unwrap(),
            )
        })
        .collect();
    let required = Sample::fft_scratch_len(n).unwrap();
    let capacity = required * WORKERS.min(frames);
    let mut single = vec![ZERO; required];
    let mut multi = vec![ZERO; capacity];
    let mut sequential = || {
        serial(
            black_box(&inputs),
            n,
            direction,
            reuse.then_some(&mut single[..]),
        )
    };
    let mut parallel = || {
        let x = black_box(&inputs);
        if reuse {
            x.par_fft_with_scratch(n, direction, &mut multi).unwrap()
        } else {
            x.par_fft(n, direction).unwrap()
        }
    };
    let expected = sequential();
    let computed = parallel();
    assert_eq!(expected.len(), computed.len());
    assert!(
        expected
            .iter()
            .zip(computed)
            .all(|(x, y)| { x.re.to_bits() == y.re.to_bits() && x.im.to_bits() == y.im.to_bits() })
    );
    if check {
        return;
    }
    let repeats = 1024 / inputs.len();
    let mut a = [0u128; 11];
    let mut b = [0u128; 11];
    for i in 0..a.len() {
        if i % 2 == 0 {
            a[i] = timed(&mut sequential, repeats);
            b[i] = timed(&mut parallel, repeats);
        } else {
            b[i] = timed(&mut parallel, repeats);
            a[i] = timed(&mut sequential, repeats);
        }
    }
    a.sort_unstable();
    b.sort_unstable();
    println!(
        "{direction:?},{n},{frames},{reuse},{required},{capacity},{repeats},{},{},{},{},{},{},{:.3}",
        a[2],
        a[5],
        a[8],
        b[2],
        b[5],
        b[8],
        a[5] as f64 / b[5] as f64
    );
}

fn main() -> Result<(), Box<dyn std::error::Error>> {
    ThreadPoolBuilder::new()
        .num_threads(WORKERS)
        .build_global()?;
    let check = std::env::args().nth(1).as_deref() == Some("--check");
    if !check {
        println!(
            "direction,n,frames,reuse,serial_scratch,rayon_scratch,repeats,serial_q1_ns,serial_ns,serial_q3_ns,rayon_q1_ns,rayon_ns,rayon_q3_ns,speedup"
        );
    }
    for direction in [FftDirection::Forward, FftDirection::Inverse] {
        for frames in [1, 3, 8, 16, 64] {
            for n in [4, 16, 15] {
                measure(n, frames, direction, false, check);
                if !n.is_power_of_two() {
                    measure(n, frames, direction, true, check);
                }
            }
        }
    }
    Ok(())
}
