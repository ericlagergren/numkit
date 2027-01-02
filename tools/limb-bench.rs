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
    // Inline inputs use digit counts instead of word counts. Include
    // both sides of the one-word quotient cutoff for each divisor size.
    let mut inline_seed = seed;
    for digits in [18, 19, 20, 34, 38] {
        for p in [16, 18, 19, 20] {
            let mut value = || {
                text(2, &mut inline_seed)[..digits]
                    .parse::<Decimal>()
                    .unwrap()
            };
            let pairs: Vec<_> = (0..128).map(|_| (value(), value())).collect();
            let mut ctx = Context::new(p).unwrap();
            let (_, t) = timed(32, || {
                for (x, y) in &pairs {
                    let _ = black_box(ctx.div(black_box(x), black_box(y)));
                }
            });
            let hash = pairs.iter().fold(0u64, |sum, (x, y)| {
                sum.rotate_left(7) ^ fingerprint(&ctx.div(x, y))
            });
            println!(
                "inline_div,{digits},{p},{:.3},{hash:x}-{:?}",
                t / pairs.len() as f64,
                ctx.status()
            );
        }
    }
    let mut cases = Vec::new();
    for n in [
        16usize, 23, 24, 31, 32, 33, 40, 47, 48, 49, 64, 80, 95, 96, 127, 128, 160, 192, 224, 256,
        320, 448, 512, 640, 768, 1024, 1536, 2048, 2077, 3072, 4096, 4154, 8192,
    ] {
        cases.push(("div_rem", 2 * n, n));
    }
    for m in [128, 1024, 8192] {
        for gap in [8, 15, 16, 24, 31, 32, 33, 64, 96] {
            cases.push(("div_rem", m + gap, m));
        }
    }
    for m in [2048, 2077, 4096, 4154] {
        for n in [5 * m, 9 * m] {
            cases.push(("div_rem", n, m));
        }
    }
    for m in [64, 512, 2048] {
        cases.push(("radix_power", 2 * m, m));
        cases.push(("half_shift", 2 * m, m));
    }
    for (op, n, m) in cases {
        let x: Decimal = text(n, &mut seed).parse().unwrap();
        let digits = match op {
            "radix_power" => format!("1{}", "0".repeat(19 * (m - 1))),
            "half_shift" => text(m / 2, &mut seed) + &"0".repeat(19 * (m / 2)),
            _ => text(m, &mut seed),
        };
        let y: Decimal = digits.parse().unwrap();
        let mut c = Context::new(20 * n).unwrap();
        let ((q, r), t) = timed((250000 / (n * m)).clamp(1, 256), || {
            c.div_rem(black_box(&x), black_box(&y))
        });
        println!(
            "{op},{n},{m},{t:.3},{:x}-{:x}-{:?}",
            fingerprint(&q),
            fingerprint(&r),
            c.status()
        );
    }
    for n in [
        3, 6, 11, 27, 53, 106, 264, 512, 1023, 1024, 1025, 1040, 1041, 1152, 1153, 2048, 2049,
        2064, 2065, 2304, 2305, 4095, 4096, 4097, 4480, 4481, 5264, 8192, 8576, 8577, 16384,
    ] {
        rounded(n, n, &mut seed);
    }
    for (n, m) in [
        (2, 25),
        (3, 7),
        (3, 100),
        (8, 512),
        (27, 120),
        (53, 211),
        (128, 512),
        (216, 432),
        (216, 433),
        (256, 1024),
        (512, 2048),
        (768, 3072),
        (769, 3076),
        (2048, 54),
        (2048, 1000),
        (1024, 2048),
    ] {
        rounded(n, m, &mut seed);
    }
    for (digits, p) in [
        (34, 34),
        (1024, 34),
        (512, 512),
        (1000, 1000),
        (1216, 1216),
        (4096, 4096),
        (10_000, 3072),
    ] {
        fused(digits, p, &mut seed);
    }
    for (n, p) in [
        (11, 22),
        (54, 54),
        (54, 108),
        (264, 528),
        (384, 384),
        (385, 386),
        (1024, 2048),
        (1024, 1024),
        (2048, 2048),
        (4096, 4096),
        (1025, 1024),
        (1088, 1088),
        (1152, 1152),
        (1153, 1152),
        (2049, 2048),
    ] {
        candidates(n, p, &mut seed);
    }
    for n in [8, 16, 32, 53, 106, 264, 512, 1024, 2048, 4096] {
        short_answer(n, &mut seed);
    }
}

/// For rounded division, n and m count input and result words respectively.
fn rounded(n: usize, m: usize, seed: &mut u64) {
    let x: Decimal = text(n, seed).parse().unwrap();
    let y: Decimal = text(n, seed).parse().unwrap();
    let mut c = Context::new(19 * m).unwrap();
    let count = (350000 / (n * m)).clamp(2, 2048);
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

/// Report input and output widths in decimal digits for fused products.
fn fused(digits: usize, p: usize, seed: &mut u64) {
    let n = digits.div_ceil(19);
    let x: Decimal = text(n, seed)[..digits].parse().unwrap();
    let y: Decimal = text(n, seed)[..digits].parse().unwrap();
    let mut exact = Context::UNLIMITED;
    let product = exact.mul(&x, &y);
    let exp = product.precision() - p;
    let head = text(p.div_ceil(19), seed);
    let z: Decimal = format!("{}e{exp}", &head[..p]).parse().unwrap();
    let mut ctx = Context::new(p).unwrap();
    let count = (1_000_000 / (n * n)).clamp(8, 4096);
    for (name, addend) in [
        ("fma", z.clone()),
        ("fma_sub", z.with_sign(true)),
        ("fma_tiny", Decimal::new(-1, 10_000)),
        ("fma_cancel", product.with_sign(true)),
    ] {
        let (q, t) = timed(count, || {
            ctx.fma(black_box(&x), black_box(&y), black_box(&addend))
        });
        println!(
            "{name},{digits},{p},{t:.3},{:x}-{:?}",
            fingerprint(&q),
            ctx.clear_status()
        );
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
    let count = (400_000 / (n * p)).clamp(3, 1024);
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
