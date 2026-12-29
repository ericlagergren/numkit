//! Count the cost of materializing a decoded column for repeated scans.
use std::{hint::black_box, sync::atomic::Ordering::Relaxed, time::Instant};

use super::counter;

fn sample(run: &mut impl FnMut() -> u64, rows: usize) -> f64 {
    let start = Instant::now();
    let mut calls = 0;
    loop {
        black_box(run());
        calls += 1;
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 4 {
            return elapsed.as_secs_f64() * 1e9 / calls as f64 / rows as f64;
        }
    }
}

pub(super) fn scan<T>(column: &[T], passes: usize, key: &impl Fn(T) -> u64) -> u64
where
    T: Copy,
{
    (0..passes).fold(0_u64, |acc, _| {
        let sum = black_box(column)
            .iter()
            .copied()
            .map(key)
            .fold(0, u64::wrapping_add);
        acc.wrapping_add(black_box(sum))
    })
}

pub(super) fn write<T: Copy, U>(input: &[T], output: &mut [U], convert: &impl Fn(T) -> U) {
    for (&x, dest) in black_box(input).iter().zip(output.iter_mut()) {
        *dest = convert(x);
    }
    black_box(output);
}

// Monomorphize the scan functions so repeated field access does not pay
// an indirect call per row. Keep pack and unpack as in the storage study.
pub(super) fn measure<T: Copy, U: Copy>(
    label: &str,
    source: &[T],
    unpack: impl Fn(T) -> U,
    pack: impl Fn(U) -> T,
    canonical: impl Fn(T) -> T,
    (packed_key, decoded_key): (impl Fn(T) -> u64, impl Fn(U) -> u64),
    bits: impl Fn(T) -> u128,
) {
    for rows in [128, source.len()] {
        let input = &source[..rows];
        let mut decoded = vec![unpack(input[0]); rows];
        let mut left = vec![input[0]; rows];
        let mut right = left.clone();
        for passes in [1, 4, 16] {
            let mut packed = || {
                let value = scan(input, passes, &packed_key);
                write(input, &mut left, &canonical);
                value
            };
            let mut expanded = || {
                write(input, &mut decoded, &unpack);
                let value = scan(&decoded, passes, &decoded_key);
                write(&decoded, &mut right, &pack);
                value
            };
            assert_eq!(packed(), expanded());
            for trial in 0..4 {
                let (x, y) = if trial % 2 == 0 {
                    (sample(&mut packed, rows), sample(&mut expanded, rows))
                } else {
                    let y = sample(&mut expanded, rows);
                    (sample(&mut packed, rows), y)
                };
                println!("{label},{rows},{passes},{trial},{x:.3},{y:.3}");
            }
            for (i, (&x, &y)) in input.iter().zip(&decoded).enumerate() {
                assert_eq!(packed_key(x), decoded_key(y));
                assert_eq!(bits(left[i]), bits(right[i]));
            }
        }
    }
}

pub(super) fn block_rows<T>() -> usize {
    16 * 1024 / size_of::<T>()
}

// Measure the additional live bytes requested from the global allocator.
// Each scratch column needs one allocation and stays live throughout scans.
fn scratch<T: Copy>(seed: T, rows: usize) -> (Vec<T>, usize) {
    let base = counter::LIVE.load(Relaxed);
    let before = counter::calls();
    let data = vec![seed; rows];
    let bytes = counter::LIVE.load(Relaxed) - base;
    assert_eq!(counter::calls() - before, 1);
    assert_eq!(bytes, rows * size_of::<T>());
    (data, bytes)
}

pub(super) fn blocks<T: Copy, U: Copy>(
    label: &str,
    input: &[T],
    seed: U,
    packed: impl Fn(&[T], &mut [T], usize) -> u64,
    decoded: impl Fn(&[T], &mut [T], &mut [U], usize) -> u64,
    bits: impl Fn(T) -> u128,
    check: bool,
) {
    let rows = input.len();
    let n = block_rows::<U>();
    let (mut full, full_bytes) = scratch(seed, rows);
    let (mut block, block_bytes) = scratch(seed, n);
    eprintln!("{label} {n} rows/block, {full_bytes} full bytes, {block_bytes} block bytes");
    let mut direct = vec![input[0]; rows];
    let mut whole = direct.clone();
    let mut tiled = direct.clone();
    for passes in [1, 4, 16] {
        let mut a = || packed(input, &mut direct, passes);
        let mut b = || decoded(input, &mut whole, &mut full, passes);
        let mut c = || decoded(input, &mut tiled, &mut block, passes);
        let before = counter::calls();
        let expected = a();
        assert_eq!(b(), expected);
        assert_eq!(c(), expected);
        assert_eq!(counter::calls(), before);

        if !check {
            // Every path appears first, second and third equally often.
            let orders = [
                [0, 1, 2],
                [2, 1, 0],
                [1, 2, 0],
                [0, 2, 1],
                [2, 0, 1],
                [1, 0, 2],
            ];
            for (trial, order) in orders.into_iter().enumerate() {
                let before = counter::calls();
                let mut times = [0.; 3];
                for id in order {
                    times[id] = match id {
                        0 => sample(&mut a, rows),
                        1 => sample(&mut b, rows),
                        _ => sample(&mut c, rows),
                    };
                }
                assert_eq!(counter::calls(), before);
                let [x, y, z] = times;
                println!("{label},{rows},{n},{passes},{trial},{x:.3},{y:.3},{z:.3}");
            }
        }
        for ((&x, &y), &z) in direct.iter().zip(&whole).zip(&tiled) {
            assert_eq!(bits(x), bits(y));
            assert_eq!(bits(x), bits(z));
        }
    }
}
