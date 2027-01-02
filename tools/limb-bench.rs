//! Focused public API comparison against the immediate PR parent. Widths count 19-digit words.
use std::{hint::black_box, time::Instant};

use numkit::{Context, Decimal};

fn text(n: usize, s: &mut u64) -> String {
    (0..19 * n)
        .map(|_| {
            *s ^= *s << 13;
            *s ^= *s >> 7;
            *s ^= *s << 17;
            char::from(b'1' + (*s % 9) as u8)
        })
        .collect()
}

fn timed<T>(n: usize, mut f: impl FnMut() -> T) -> (T, f64) {
    let result = black_box(f());
    let start = Instant::now();
    for _ in 0..n {
        let _ = black_box(f());
    }
    (result, start.elapsed().as_nanos() as f64 / n as f64)
}

fn fingerprint(x: &Decimal) -> u64 {
    x.coefficient().iter_u64_digits().fold(
        x.exponent() as u64 ^ x.is_sign_negative() as u64,
        |h, v| {
            h.rotate_left(17)
                .wrapping_add(v)
                .wrapping_mul(0x9e3779b97f4a7c15)
        },
    )
}

fn main() {
    let args: Vec<_> = std::env::args().collect();
    let mut seed = args[2].parse().unwrap();
    // Rerun the noisy short controls with many timed calls per seed.
    for n in [
        3, 11, 32, 53, 106, 512, 1023, 1024, 1025, 1040, 1041, 1152, 1153, 2048, 2049, 2064, 2065,
        2304, 4096,
    ] {
        rounded(n, n, &mut seed);
    }
    for (n, m) in [
        (512, 2048),
        (768, 3072),
        (769, 3076),
        (2048, 1000),
        (2048, 54),
    ] {
        rounded(n, m, &mut seed);
    }
    for (n, m) in [(384, 384), (385, 386), (1024, 2048)] {
        candidates(n, m, &mut seed);
    }
    for m in [64, 512, 2048] {
        let n = 2 * m;
        let x: Decimal = text(n, &mut seed).parse().unwrap();
        let y: Decimal = format!("1{}", "0".repeat(19 * (m - 1))).parse().unwrap();
        let mut c = Context::new(20 * n).unwrap();
        let ((q, r), t) = timed(1_024, || c.div_rem(black_box(&x), black_box(&y)));
        println!(
            "radix_power,{n},{m},{t:.3},{:x}-{:x}-{:?}",
            fingerprint(&q),
            fingerprint(&r),
            c.status()
        );
    }
    short_answer(2048, &mut seed);
}

fn rounded(n: usize, m: usize, seed: &mut u64) {
    let x: Decimal = text(n, seed).parse().unwrap();
    let y: Decimal = text(n, seed).parse().unwrap();
    let mut c = Context::new(19 * m).unwrap();
    let count = (1_000_000 / (n * m)).clamp(8, 4096);
    let (q, t) = timed(count, || c.div(black_box(&x), black_box(&y)));
    println!(
        "div,{n},{m},{t:.3},{:x}-{:?}",
        fingerprint(&q),
        c.clear_status()
    );

    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    let (_, t) = timed(count, || {
        black_box(c.div_into_with_scratch(&mut out, black_box(&x), black_box(&y), &mut scratch));
    });
    println!(
        "div_scratch,{n},{m},{t:.3},{:x}-{:?}",
        fingerprint(&out),
        c.clear_status()
    );

    if n == m {
        let mut exact = Context::UNLIMITED;
        if n <= 2048 {
            let factor: Decimal = text(n.div_ceil(2), seed).parse().unwrap();
            let product = exact.mul(&y, &factor);
            let scaled = exact.mul(&y, &Decimal::from(125));
            for (name, d) in [("div_product", &y), ("div_decimal", &scaled)] {
                let (q, t) = timed(count, || c.div(black_box(&product), black_box(d)));
                println!(
                    "{name},{n},{m},{t:.3},{:x}-{:?}",
                    fingerprint(&q),
                    c.clear_status()
                );
            }
        }
        let count = (2_000_000 / n).clamp(512, 8192);
        for (name, a) in [
            ("div_exact", exact.mul(&y, &Decimal::from(13))),
            ("div_above", exact.add(&y, &Decimal::ONE)),
            ("div_near", exact.sub(&y, &Decimal::ONE)),
        ] {
            let (q, t) = timed(count, || c.div(black_box(&a), black_box(&y)));
            println!(
                "{name},{n},{m},{t:.3},{:x}-{:?}",
                fingerprint(&q),
                c.clear_status()
            );
        }
    }
}

/// Exercise exact products and both signs of a nonzero residual. Keep p
/// independent of n so the scaled case can straddle a radix word boundary.
fn candidates(n: usize, p: usize, seed: &mut u64) {
    let mut exact = Context::UNLIMITED;
    let g: Decimal = text(n, seed).parse().unwrap();
    let q: Decimal = text(p / 2, seed).parse().unwrap();
    let product = exact.mul(&g, &q);
    let above = exact.add(&product, &Decimal::ONE);
    let below = exact.sub(&product, &Decimal::ONE);
    let scaled = exact.mul(&g, &Decimal::from(125));
    let mut c = Context::new(19 * p).unwrap();
    let count = (2_000_000 / (n * p)).clamp(8, 1024);
    for (op, x, y) in [
        ("div_candidate", &product, &g),
        ("div_add_one", &above, &g),
        ("div_sub_one", &below, &g),
        ("div_scaled_add", &above, &scaled),
        ("div_scaled_sub", &below, &scaled),
    ] {
        let (value, ns) = timed(count, || c.div(black_box(x), black_box(y)));
        let status = c.clear_status();
        if op == "div_candidate" {
            assert!(value.total_cmp(&q).is_eq());
            assert_eq!(status, numkit::Status::EMPTY);
        } else {
            assert_eq!(status, numkit::Status::INEXACT | numkit::Status::ROUNDED);
        }
        let mut work = numkit::Scratch::new();
        let mut out = Decimal::ZERO;
        let (_, warm) = timed(count, || {
            black_box(c.div_into_with_scratch(&mut out, black_box(x), black_box(y), &mut work));
        });
        assert!(out.total_cmp(&value).is_eq());
        assert_eq!(c.clear_status(), status);
        let digest = fingerprint(&value);
        println!("{op},{n},{p},{ns:.3},{digest:x}-{status:?}");
        println!("{op}_scratch,{n},{p},{warm:.3},{digest:x}-{status:?}");
    }
}

/// Ratios with a short terminating answer and long dense operands.
fn short_answer(n: usize, seed: &mut u64) {
    let mut exact = Context::UNLIMITED;
    let g: Decimal = text(n, seed).parse().unwrap();
    let d = exact.mul(&g, &Decimal::from(125));
    let x = exact.mul(&g, &Decimal::from(13));
    let mut c = Context::new(19 * n).unwrap();
    for (op, numerator, want) in [
        ("div_one_over_125", &g, "0.008"),
        ("div_thirteen_over_125", &x, "0.104"),
    ] {
        let (value, ns) = timed((60000 / n).clamp(8, 2048), || {
            c.div(black_box(numerator), black_box(&d))
        });
        assert!(value.total_cmp(&want.parse().unwrap()).is_eq());
        let status = c.clear_status();
        assert_eq!(status, numkit::Status::EMPTY);
        println!("{op},{n},{n},{ns:.3},{:x}-{status:?}", fingerprint(&value));
    }
}
