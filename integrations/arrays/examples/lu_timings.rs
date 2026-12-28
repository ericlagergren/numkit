//! Time dense partial-pivoted LU, including conversion to the packed result.
#![allow(clippy::unwrap_used, reason = "a failure here should stop the program")]
use std::{hint::black_box, time::Instant};

use ndarray::Array2;
use numkit::{Context, Decimal as D, Status};
use numkit_arrays::{DecimalBlockedLu, DecimalLu, Lu};

fn factor(a: &Array2<D>, width: usize, parallel: bool) -> (Lu<Array2<D>>, Status) {
    let mut cx = Context::new(18).unwrap();
    let lu = if parallel {
        a.par_decimal_lu_blocked(width, &mut cx)
    } else if width == 0 {
        a.decimal_lu(&mut cx)
    } else {
        a.decimal_lu_blocked(width, &mut cx)
    }
    .unwrap();
    (lu, cx.status())
}

fn main() {
    let pool = rayon::ThreadPoolBuilder::new()
        .num_threads(3)
        .build()
        .unwrap();
    println!("n,method,block_size,min_ms,median_ms,max_ms");
    pool.install(|| {
        for n in [16, 32, 64, 128, 160] {
            let a = Array2::from_shape_fn((n, n), |(i, j)| {
                let row = n - 1 - i;
                if row == j {
                    D::from(20000)
                } else {
                    D::from(((row * 43 + j * 17 + i * j * 7) % 197) as i32 - 98)
                }
            });
            let (reference, flags) = factor(&a, if n <= 128 { 0 } else { 16 }, false);
            let cases = [
                ("plain", 0, false),
                ("blocked", 16, false),
                ("rayon", 16, true),
            ];
            let mut samples = [[0.; 3]; 5];
            for (k, run) in samples.iter_mut().enumerate() {
                for t in 0..3 {
                    let index = (k + t) % 3;
                    let (_, w, par) = cases[index];
                    if n > 128 && w == 0 {
                        continue;
                    }
                    let start = Instant::now();
                    let (result, actual_flags) = black_box(factor(&a, w, par));
                    run[index] = start.elapsed().as_secs_f64() * 1000.;
                    assert_eq!(actual_flags, flags);
                    assert_eq!(result.permutation(), reference.permutation());
                    assert!(
                        result
                            .packed()
                            .iter()
                            .zip(reference.packed())
                            .all(|(a, b)| a.total_cmp(b).is_eq())
                    );
                }
            }
            for (index, (label, w, _)) in cases.into_iter().enumerate() {
                if n > 128 && w == 0 {
                    continue;
                }
                let mut times = samples.map(|run| run[index]);
                times.sort_by(f64::total_cmp);
                println!(
                    "{n},{label},{w},{:.3},{:.3},{:.3}",
                    times[0], times[2], times[4]
                );
            }
        }
    });
}
