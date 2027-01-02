//! Compare identical scalar and batch operations in caller-owned storage.
use std::hint::black_box;

use numkit::{Fixed64, Rounding};

mod measure;

fn main() -> Result<(), Box<dyn std::error::Error>> {
    println!("operation,rows,median_ns_per_row");
    // Compare short slices and partial blocks with their full-block neighbors.
    for n in [1, 7, 8, 31, 32, 33, 64, 65, 71, 72, 1024, 65537] {
        let mut a: Vec<_> = (0..n)
            .map(|i| Fixed64::<3>::from_raw(i as i64 - 345))
            .collect();
        let b = vec![Fixed64::<2>::from_raw(123); n];
        let mut out = vec![Fixed64::<2>::ZERO; n];
        let mut expected = out.clone();
        let mode = Rounding::HalfEven;
        measure::run("scalar_mul_to", n, || {
            for ((x, y), slot) in black_box(&a).iter().zip(black_box(&b)).zip(&mut expected) {
                *slot = x.checked_mul_to(*y, mode)?;
            }
            black_box(&expected);
            Ok(())
        })?;
        measure::run("batch_mul_to", n, || {
            Fixed64::batch_mul_to(black_box(&a), black_box(&b), &mut out, mode)?;
            black_box(&out);
            Ok(())
        })?;
        assert_eq!(out, expected);
        measure::run("scalar_rescale", n, || {
            for (x, slot) in black_box(&a).iter().zip(&mut expected) {
                *slot = x.checked_rescale(mode)?;
            }
            black_box(&expected);
            Ok(())
        })?;
        measure::run("batch_rescale", n, || {
            Fixed64::batch_rescale(black_box(&a), &mut out, mode)?;
            black_box(&out);
            Ok(())
        })?;
        assert_eq!(out, expected);
        measure::run("scalar_mul_add", n, || {
            for ((x, y), slot) in black_box(&b).iter().zip(black_box(&b)).zip(&mut expected) {
                *slot = x.checked_mul_add(*y, *x, mode)?;
            }
            black_box(&expected);
            Ok(())
        })?;
        measure::run("batch_mul_add", n, || {
            Fixed64::batch_mul_add(black_box(&b), black_box(&b), black_box(&b), &mut out, mode)?;
            black_box(&out);
            Ok(())
        })?;
        assert_eq!(out, expected);
        // Contrast an occasional wide product with a column of wide
        // products. Both results fit after rounding.
        if n >= 64 {
            for (label, stride) in [("batch_mul_to_wide_row", 64), ("batch_mul_to_all_wide", 1)] {
                for x in a.iter_mut().step_by(stride) {
                    *x = Fixed64::from_raw(1 << 59);
                }
                for ((x, y), slot) in a.iter().zip(&b).zip(&mut expected) {
                    *slot = x.checked_mul_to(*y, mode)?;
                }
                measure::run(label, n, || {
                    Fixed64::batch_mul_to(black_box(&a), black_box(&b), &mut out, mode)?;
                    black_box(&out);
                    Ok(())
                })?;
                assert_eq!(out, expected);
            }
        }
        measure::run("scalar_add", n, || {
            for ((x, y), slot) in black_box(&b).iter().zip(black_box(&b)).zip(&mut expected) {
                *slot = x.checked_add(*y)?;
            }
            black_box(&expected);
            Ok(())
        })?;
        measure::run("batch_add", n, || {
            Fixed64::batch_add(black_box(&b), black_box(&b), &mut out)?;
            black_box(&out);
            Ok(())
        })?;
        assert_eq!(out, expected);
    }
    Ok(())
}
