//! A paired comparison of checked rows, public batch calls and two matched kernels.
#![forbid(unsafe_code)]

use std::{hint::black_box, time::Instant};

use numkit::{ConversionError, Fixed32, Fixed64, batch::BatchError};

use crate::rows::{Kernel, Outcome, Word};

mod rows;
#[cfg(test)]
mod tests;

const PAIRS: usize = 20;

fn view<T>(storage: &mut [T], n: usize, shift: usize) -> &mut [T] {
    let start = storage.as_ptr().align_offset(32) + shift;
    let result = &mut storage[start..start + n];
    assert_eq!(result.as_ptr().addr() % 32, shift * size_of::<T>());
    result
}

fn inputs<T: Word, const SUB: bool>(a: &mut [T], b: &mut [T], mut seed: u64, fail: Option<usize>) {
    // One spare sign bit guarantees that both operations fit.
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        T::narrow(i128::from((seed as i64) >> (65 - T::BITS))).unwrap()
    };
    for (x, y) in a.iter_mut().zip(&mut *b) {
        *x = next();
        *y = next();
    }
    if let Some(i) = fail {
        let top = 1i128 << (T::BITS - 1);
        a[i] = T::narrow(top - 1).unwrap();
        b[i] = T::narrow(if SUB { -1 } else { 1 }).unwrap();
        if i + 1 < a.len() {
            a[i + 1] = T::narrow(-top).unwrap();
            b[i + 1] = T::narrow(if SUB { 1 } else { -1 }).unwrap();
        }
    }
}

// Independent exact arithmetic, including the destination after a failure.
fn reference<T: Word, const SUB: bool>(a: &[T], b: &[T], out: &mut [T]) -> Outcome {
    if a.len() != out.len() || b.len() != out.len() {
        return Err(BatchError::Length);
    }
    for (index, ((x, y), slot)) in a.iter().zip(b).zip(out).enumerate() {
        let (x, y) = (x.widen(), y.widen());
        *slot = T::narrow(if SUB { x - y } else { x + y }).ok_or(BatchError::Row {
            index,
            error: ConversionError::Range,
        })?;
    }
    Ok(())
}

fn check<T: Word, const SUB: bool>(a: &[T], b: &[T], out: &mut [T]) -> Option<BatchError> {
    let saved = out.to_vec();
    let mut expected = saved.clone();
    let result = reference::<T, SUB>(a, b, &mut expected);
    for (id, kernel) in T::methods::<SUB>().iter().enumerate() {
        out.copy_from_slice(&saved);
        assert_eq!(kernel(a, b, out), result, "method {id}");
        assert_eq!(out, expected, "method {id}");
    }
    result.err()
}

fn measure<T>(f: Kernel<T>, a: &[T], b: &[T], out: &mut [T], count: usize) -> u128 {
    let start = Instant::now();
    for _ in 0..count {
        let _ = black_box(f(black_box(a), black_box(b), black_box(out)));
        black_box(&*out);
    }
    start.elapsed().as_nanos()
}

fn suite<T: Word, const SUB: bool>(seed: u64) {
    let op = if SUB { "sub" } else { "add" };
    for (n, shifted, fail) in [
        (1, false, None),
        (7, false, None),
        (8, false, None),
        (64, false, None),
        (65, true, None),
        (1024, false, None),
        (1024, true, None),
        (65537, true, None),
        (4194305, true, None),
        (1024, true, Some(0)),
        (1024, true, Some(2)),
        (1024, true, Some(509)),
        (1025, true, Some(1024)),
    ] {
        let storage = || vec![T::narrow(17).unwrap(); n + 16];
        let (mut x, mut y, mut z) = (storage(), storage(), storage());
        let shift = usize::from(shifted);
        let a = view(&mut x, n, shift);
        let b = view(&mut y, n, 2 * shift);
        let out = view(&mut z, n, 3 * shift);
        inputs::<T, SUB>(a, b, seed, fail);
        let expected = fail.map(|index| BatchError::Row {
            index,
            error: ConversionError::Range,
        });
        assert_eq!(check::<T, SUB>(a, b, out), expected);
        let fingerprint = a.iter().chain(b.iter()).fold(0u64, |state, x| {
            state.rotate_left(11).wrapping_add(x.widen() as u64)
        });
        let methods = T::methods::<SUB>();
        let count = (1usize << 20)
            .div_ceil(fail.map_or(n, |i| i + 1))
            .min(65536);
        for f in methods {
            measure(f, a, b, out, count.div_ceil(8));
        }
        let mut samples = [[0; 4]; PAIRS];
        // Rotate through all four starting positions, reversing every four trials.
        for (trial, row) in samples.iter_mut().enumerate() {
            for j in 0..4 {
                let i = (trial + if trial & 4 == 0 { j } else { 3 - j }) % 4;
                row[i] = measure(methods[i], a, b, out, count);
            }
        }
        let failure = fail.map_or(String::new(), |i| i.to_string());
        print!(
            "{seed},{},{op},{n},{shift},{failure},{fingerprint:016x},{count}",
            T::BITS
        );
        for (i, _) in methods.iter().enumerate() {
            print!(",{}", samples.map(|row| row[i].to_string()).join(" "));
        }
        println!();
    }
}

fn main() {
    println!("seed,bits,op,n,shift,fail,input,calls,scalar_ns,public_ns,plain_ns,explicit_ns");
    for seed in [17, 919] {
        suite::<Fixed32<2>, false>(seed);
        suite::<Fixed32<2>, true>(seed);
        suite::<Fixed64<2>, false>(seed);
        suite::<Fixed64<2>, true>(seed);
    }
}
