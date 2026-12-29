//! Paired trials for the private decimal storage experiments.
use std::{hint::black_box, time::Instant};

fn sample<T>(run: &impl Fn() -> T, rows: usize) -> f64 {
    let start = Instant::now();
    let mut count = 0_u64;
    loop {
        for _ in 0..8 {
            black_box(run());
        }
        count += 8;
        let elapsed = start.elapsed();
        if elapsed.as_millis() >= 4 {
            return elapsed.as_secs_f64() * 1e9 / count as f64 / rows as f64;
        }
    }
}

fn paired<T, U>(
    label: &str,
    case: &str,
    n: usize,
    m: usize,
    left: impl Fn() -> T,
    right: impl Fn() -> U,
) {
    black_box(left());
    black_box(right());
    for trial in 0..11 {
        let (x, y) = if trial % 2 == 0 {
            (sample(&left, n), sample(&right, m))
        } else {
            let y = sample(&right, m);
            (sample(&left, n), y)
        };
        println!("{label},{case},{trial},{n},{m},{x:.3},{y:.3}");
    }
}

fn scan<T>(values: &[T], key: impl Fn(&T) -> u64) -> u64 {
    black_box(values).iter().map(key).fold(0, u64::wrapping_add)
}

pub(super) fn compare<T: Copy, U: Copy, V>(
    label: &str,
    source: &[T],
    widen: fn(T) -> U,
    contract: fn(U) -> V,
    key: impl Fn(&T) -> u64 + Copy,
    wide_key: impl Fn(&U) -> u64 + Copy,
) {
    let wide: Vec<_> = source.iter().copied().map(widen).collect();
    paired(
        label,
        "convert",
        128,
        128,
        || {
            for &x in black_box(&source[..128]) {
                black_box(widen(x));
            }
        },
        || {
            for &x in black_box(&wide[..128]) {
                let _ = black_box(contract(x));
            }
        },
    );

    // Both widths visit equal rows in the first two cases. In the last,
    // both occupy the same number of bytes, so the wider scan visits fewer.
    let wide_rows = source.len() / 2;
    let rows = wide_rows * size_of::<U>() / size_of::<T>();
    assert_eq!(rows * size_of::<T>(), wide_rows * size_of::<U>());
    for (case, n, m) in [
        ("small", 128, 128),
        ("large", source.len(), source.len()),
        ("bytes", rows, wide_rows),
    ] {
        assert_eq!(scan(&source[..n], key), scan(&wide[..n], wide_key));
        if n != m {
            assert_eq!(scan(&source[..m], key), scan(&wide[..m], wide_key));
        }
        paired(
            label,
            case,
            n,
            m,
            || scan(&source[..n], key),
            || scan(&wide[..m], wide_key),
        );
    }
}
