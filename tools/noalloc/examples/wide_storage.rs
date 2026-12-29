//! Storage experiment only. The 512-bit records implement no decimal arithmetic.
use std::{hint::black_box, time::Instant};

use numkit::{Fixed256, Scaled256};

// 36 MiB for the narrowest layout. Half as many 64-byte records fit.
const ROWS: usize = 18 * 65_536;

#[derive(Clone, Copy)]
struct Fixed512<const S: i16>([u64; 8]);

// Follow Scaled256's byte storage to avoid four bytes of tail padding.
#[derive(Clone, Copy)]
struct Scaled512 {
    words: [[u8; 8]; 8],
    scale: i32,
}

fn extend([a, b, c, d]: [u64; 4]) -> [u64; 8] {
    let high = (d as i64 >> 63) as u64;
    [a, b, c, d, high, high, high, high]
}

fn narrow(words: [u64; 8]) -> Option<[u64; 4]> {
    let [a, b, c, d, e, f, g, h] = words;
    let sign = (d as i64 >> 63) as u64;
    (e == sign && f == sign && g == sign && h == sign).then_some([a, b, c, d])
}

// Keep identifiable symbols for measuring the conversion code.
#[inline(never)]
fn widen_fixed<const S: i16>(x: Fixed256<S>) -> Fixed512<S> {
    Fixed512(extend(x.raw()))
}

#[inline(never)]
fn narrow_fixed<const S: i16>(x: Fixed512<S>) -> Option<Fixed256<S>> {
    narrow(x.0).map(Fixed256::from_raw)
}

#[inline(never)]
fn widen_scaled(x: Scaled256) -> Scaled512 {
    Scaled512 {
        words: extend(x.raw()).map(u64::to_ne_bytes),
        scale: x.scale(),
    }
}

#[inline(never)]
fn narrow_scaled(x: Scaled512) -> Option<Scaled256> {
    narrow(x.words.map(u64::from_ne_bytes)).map(|raw| Scaled256::new(raw, x.scale))
}

fn check() {
    type Unit = Fixed256<2>;
    for value in [
        Unit::MIN,
        Unit::from_i128(-1),
        Unit::ZERO,
        Unit::from_i128(1),
        Unit::MAX,
    ] {
        let wide = widen_fixed(value);
        let sign = if value.is_sign_negative() {
            u64::MAX
        } else {
            0
        };
        assert_eq!(&wide.0[..4], &value.raw());
        assert_eq!(wide.0[4..], [sign; 4]);
        assert_eq!(narrow_fixed(wide), Some(value));
        for index in 4..8 {
            let mut corrupted = wide;
            corrupted.0[index] ^= 1;
            assert!(narrow_fixed(corrupted).is_none());
        }
        for scale in [i32::MIN, -1, 0, 2, i32::MAX] {
            let x = Scaled256::new(value.raw(), scale);
            let y = widen_scaled(x);
            assert_eq!(y.words.map(u64::from_ne_bytes), wide.0);
            // Numeric equality ignores quantum, especially on zero.
            assert_eq!(
                narrow_scaled(y).map(|v| (v.raw(), v.scale())),
                Some((x.raw(), scale))
            );
        }
    }

    // The first coefficients outside the signed 256-bit range.
    let mut above = extend(Unit::MIN.raw());
    above[4..].fill(0);
    let mut below = extend(Unit::MAX.raw());
    below[4..].fill(u64::MAX);
    let mut minimum = [0; 8];
    minimum[7] = 1 << 63;
    for words in [above, below, minimum, minimum.map(|w| !w)] {
        assert!(narrow_fixed(Fixed512::<2>(words)).is_none());
        assert!(
            narrow_scaled(Scaled512 {
                words: words.map(u64::to_ne_bytes),
                scale: 2
            })
            .is_none()
        );
    }
}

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

// Observe the low word and sign at a fixed scale, plus the stored scale
// where it varies. The checksum intentionally does not read every byte.
fn scan<T>(values: &[T], key: impl Fn(&T) -> u64) -> u64 {
    black_box(values).iter().map(key).fold(0, u64::wrapping_add)
}

fn compare<T: Copy, U: Copy>(
    label: &str,
    source: &[T],
    widen: fn(T) -> U,
    contract: fn(U) -> Option<T>,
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
    let wide_rows = ROWS / 2;
    let rows = wide_rows * size_of::<U>() / size_of::<T>();
    assert_eq!(rows * size_of::<T>(), wide_rows * size_of::<U>());
    for (case, n, m) in [
        ("small", 128, 128),
        ("large", ROWS, ROWS),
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

fn main() {
    check();
    for (name, bytes, alignment) in [
        (
            "fixed256",
            size_of::<Fixed256<2>>(),
            align_of::<Fixed256<2>>(),
        ),
        (
            "fixed512",
            size_of::<Fixed512<2>>(),
            align_of::<Fixed512<2>>(),
        ),
        ("scaled256", size_of::<Scaled256>(), align_of::<Scaled256>()),
        ("scaled512", size_of::<Scaled512>(), align_of::<Scaled512>()),
    ] {
        eprintln!("{name} {bytes} bytes, alignment {alignment}");
    }
    if std::env::args().any(|arg| arg == "--check") {
        return;
    }
    println!("scale,case,trial,left_rows,right_rows,left_ns_per_row,right_ns_per_row");
    let rows: Vec<Fixed256<2>> = (0..ROWS as u64)
        .map(|i| {
            let a = i.wrapping_mul(0x9e37_79b9_7f4a_7c15);
            Fixed256::from_raw([a, !a, a.rotate_left(17), a.rotate_right(7)])
        })
        .collect();
    compare(
        "fixed",
        &rows,
        widen_fixed,
        narrow_fixed,
        |x| x.raw()[0] ^ (x.raw()[3] >> 63),
        |x| x.0[0] ^ (x.0[7] >> 63),
    );
    let scaled: Vec<_> = rows
        .iter()
        .enumerate()
        .map(|(i, x)| Scaled256::new(x.raw(), (i % 9) as i32 - 4))
        .collect();
    compare(
        "runtime",
        &scaled,
        widen_scaled,
        narrow_scaled,
        |x| x.raw()[0] ^ (x.raw()[3] >> 63) ^ x.scale() as u64,
        |x| {
            u64::from_ne_bytes(x.words[0]) ^ (u64::from_ne_bytes(x.words[7]) >> 63) ^ x.scale as u64
        },
    );
}
