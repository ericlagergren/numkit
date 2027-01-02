//! Dependency-free microbenchmarks. Values are parsed outside timed loops.
#![allow(
    clippy::unwrap_used,
    reason = "Invalid benchmark inputs must fail the run."
)]

use std::{hint::black_box, time::Instant};

use numkit::{
    Bid64, Bid128, Bid256, Context, Decimal, DecimalDot, DotNetDecimal, Fixed64, Fixed96, Fixed128,
    Fixed256, Interval, Rounding,
};

fn bench<T>(name: &str, mut f: impl FnMut() -> T) {
    let mut n = 1usize;
    loop {
        let start = Instant::now();
        for _ in 0..n {
            black_box(f());
        }
        if start.elapsed().as_millis() >= 10 {
            break;
        }
        n *= 2;
    }
    let mut ns = [0f64; 9];
    for value in &mut ns {
        let start = Instant::now();
        for _ in 0..n {
            black_box(f());
        }
        *value = start.elapsed().as_secs_f64() * 1e9 / n as f64;
    }
    ns.sort_by(f64::total_cmp);
    println!("{name:<26} {:>10.2} ns/op   (median of 9 × {n})", ns[4]);
}

/// Compare one-point and two-range corner evaluation at the same precision.
fn interval_corners() {
    let a = Interval::new(
        "-1.234567890123456789012345678901234"
            .parse::<Decimal>()
            .unwrap(),
        "1.345678901234567890123456789012345".parse().unwrap(),
    )
    .unwrap();
    let b = Interval::new(
        "2.345678901234567890123456789012345"
            .parse::<Decimal>()
            .unwrap(),
        "3.456789012345678901234567890123456".parse().unwrap(),
    )
    .unwrap();
    let a_point = Interval::singleton(a.as_bounds().0.clone()).unwrap();
    let b_point = Interval::singleton(b.as_bounds().0.clone()).unwrap();
    for (shape, lhs, rhs) in [
        ("left point", &a_point, &b),
        ("right point", &a, &b_point),
        ("both ranges", &a, &b),
    ] {
        let mut cx = Context::new(34).unwrap();
        bench(&format!("interval mul p34 {shape}"), || {
            black_box(lhs).mul_with(black_box(rhs), &mut cx).unwrap()
        });
        bench(&format!("interval div p34 {shape}"), || {
            black_box(lhs).div_with(black_box(rhs), &mut cx).unwrap()
        });
        bench(&format!("interval fma p34 {shape}"), || {
            black_box(lhs)
                .mul_add_with(black_box(rhs), black_box(&a), &mut cx)
                .unwrap()
        });
    }
}

/// Coefficients around the limits of one word, two words and the inline form.
fn widths() {
    for n in [14, 19, 34, 39, 1000] {
        let text = "9081726354".chars().cycle().take(n).collect::<String>();
        let x = text.parse::<Decimal>().unwrap();
        bench(&format!("parse {n} digits"), || {
            black_box(&text).parse::<Decimal>().unwrap()
        });
        bench(&format!("display {n} digits"), || black_box(&x).to_string());
    }
    let y: Decimal = format!("2.{}", "3".repeat(100_000)).parse().unwrap();
    bench("compare 100000 places", || {
        black_box(&Decimal::ONE) < black_box(&y)
    });
    let mut c = Context::DEFAULT;
    let x = Decimal::new(123456, 3);
    let y = Decimal::new(-654321, 5);
    bench("short mixed exact add", || {
        c.add(black_box(&x), black_box(&y))
    });
    for (p, coarser, finer) in [
        (16, "9876543210987654", "1234567890123456789e-6"),
        (
            34,
            "1000000000000000000000000000000000",
            "9874351620987435162098743516209874e-4",
        ),
        (
            38,
            "76435210987643521098764352109876435210",
            "198743516209874351620987435162098743516e-2",
        ),
    ] {
        let mut c = Context::new(p).unwrap();
        let x = coarser.parse::<Decimal>().unwrap();
        let y = finer.parse::<Decimal>().unwrap();
        bench(&format!("mixed-scale add p{p}"), || {
            c.add(black_box(&x), black_box(&y))
        });
        bench(&format!("mixed-scale sub p{p}"), || {
            c.sub(black_box(&x), black_box(&y))
        });
    }
    let mut c = Context::new(34).unwrap();
    let a = "7".repeat(34).parse::<Decimal>().unwrap();
    bench("34 × 34 digits mul", || {
        c.mul(black_box(&a), black_box(&a))
    });
    let n = 10i128.pow(33);
    let b = Decimal::new(3 * n + 1, 34);
    let addend = Decimal::new(2 * n + 3, 0);
    bench("34 digits fma", || {
        c.fma(black_box(&a), black_box(&b), black_box(&addend))
    });
    // Equal product exponents allow cancellation through the last digit.
    let x = Decimal::new(n + 1, 0);
    let y = Decimal::new(n - 1, 0);
    let z = Decimal::new(n, 0);
    bench("34 digits ab + cd", || {
        c.mul_add_mul(black_box(&a), black_box(&x), black_box(&y), black_box(&z))
    });
    bench("34 digits ab - cd near zero", || {
        c.mul_sub_mul(black_box(&x), black_box(&y), black_box(&z), black_box(&z))
    });
    for (a, b, p) in [
        ("1234567", "7654321", Some(16)),
        ("1234567890123456", "9876543210987654", None),
        ("1234567890123456", "9876543210987654", Some(16)),
        ("1234567890123456789", "9876543210987654321", Some(16)),
    ] {
        let precision = p.map_or_else(|| String::from("exact"), |p| format!("p{p}"));
        let name = format!("{} × {} digits mul {precision}", a.len(), b.len());
        let x = a.parse::<Decimal>().unwrap();
        let y = b.parse::<Decimal>().unwrap();
        let mut ctx = p.map_or(Context::UNLIMITED, |p| Context::new(p).unwrap());
        bench(&name, || ctx.mul(black_box(&x), black_box(&y)));
    }
    for zeros in [0, 3, 30] {
        let x = Decimal::from(7 * 10u128.pow(zeros));
        bench(&format!("reduce {zeros} zeros"), || c.reduce(black_box(&x)));
    }
}

/// Equal-quantum long inputs whose result only needs 34 digits.
fn equal_scale_sums() {
    for n in [1024, 100_000] {
        let a = format!(
            "{}e-3",
            "1234567890".chars().cycle().take(n).collect::<String>()
        )
        .parse::<Decimal>()
        .unwrap();
        let b = format!(
            "{}e-3",
            "7654321098".chars().cycle().take(n).collect::<String>()
        )
        .parse::<Decimal>()
        .unwrap();
        let mut ctx = Context::new(34).unwrap();
        let mut out = Decimal::ZERO;
        bench(&format!("{n}-digit equal-scale add"), || {
            ctx.add(black_box(&a), black_box(&b))
        });
        bench(&format!("{n}-digit equal-scale sub"), || {
            ctx.sub_into(&mut out, black_box(&a), black_box(&b));
        });
        bench(&format!("{n}-digit exact cancellation"), || {
            ctx.sub(black_box(&a), black_box(&a))
        });
    }
}

/// Long products with short, operand-sized and recursive-prefix outputs.
fn rounded_products(mut operand: impl FnMut(usize, Option<u64>) -> Decimal) {
    let mut scratch = numkit::Scratch::new();
    let mut out = Decimal::ZERO;
    for (n, m, p) in [
        (57, 57, 34),
        (58, 58, 34),
        (228, 228, 34),
        (1024, 34, 34),
        (1024, 1024, 34),
        (1024, 16, 16),
        (1024, 16, 1024),
        (1024, 1024, 16),
        (760, 760, 760),
        (1216, 1216, 1216),
        (10_000, 10_000, 34),
        (10_000, 10_000, 3072),
    ] {
        let a = operand(n, Some(0));
        let b = operand(m, Some(0));
        let mut ctx = Context::new(p).unwrap();
        let label = format!("{n} × {m} p{p}");
        bench(&format!("{label} mul"), || {
            ctx.mul(black_box(&a), black_box(&b))
        });
        bench(&format!("{label} mul reused"), || {
            black_box(ctx.mul_into_with_scratch(
                &mut out,
                black_box(&a),
                black_box(&b),
                &mut scratch,
            ));
        });
        if n == m && p <= 1216 {
            let label = format!("{n}-digit square p{p}");
            bench(&label, || ctx.mul(black_box(&a), black_box(&a)));
            bench(&format!("{label} reused"), || {
                black_box(ctx.mul_into_with_scratch(
                    &mut out,
                    black_box(&a),
                    black_box(&a),
                    &mut scratch,
                ));
            });
        }
    }
    // Compare certification, intermediate cancellation and a full-product fallback.
    let mut ctx = Context::new(34).unwrap();
    let a = operand(1024, Some(1024));
    let b = operand(1024, Some(1024));
    let c = operand(34, Some(34));
    let mut exact = Context::UNLIMITED;
    let cancel = -exact.mul(&a, &b);
    let mut with_residual = |depth| {
        let exponent = cancel.adjusted() - depth - 35;
        let residual: Decimal = format!("123456789012345678901234567890123456e{exponent}")
            .parse()
            .unwrap();
        exact.add(&cancel, &residual)
    };
    for (label, z) in [
        ("1024 × 1024 p34 fma", &c),
        ("1024 × 1024 p34 cancel 12", &with_residual(12)),
        ("1024 × 1024 p34 cancel 22", &with_residual(22)),
        ("1024 × 1024 p34 cancel", &cancel),
    ] {
        bench(label, || {
            ctx.fma(black_box(&a), black_box(&b), black_box(z))
        });
        bench(&format!("{label} reused"), || {
            black_box(ctx.fma_into_with_scratch(
                &mut out,
                black_box(&a),
                black_box(&b),
                black_box(z),
                &mut scratch,
            ));
        });
    }
    let nines: Decimal = "9".repeat(10_000).parse().unwrap();
    let other = nines.clone();
    for p in [16, 34, 3072] {
        let mut ctx = Context::new(p).unwrap();
        bench(&format!("10000 × 10000 nines p{p}"), || {
            ctx.mul(black_box(&nines), black_box(&other))
        });
        if p <= 34 {
            bench(&format!("10000 nines square p{p}"), || {
                ctx.mul(black_box(&nines), black_box(&nines))
            });
        }
    }
}

/// Rounded pairs of long products with and without close cancellation.
fn long_product_pairs(mut operand: impl FnMut(usize, Option<u64>) -> Decimal) {
    let mut exact = Context::UNLIMITED;
    for digits in [100, 1000, 10_000] {
        let [a, b, c, d] = std::array::from_fn(|_| operand(digits, Some(0)).with_sign(false));
        let scale = 6 - i32::try_from(b.adjusted()).unwrap();
        let near = exact.add(&b, &Decimal::new(7, scale));
        for p in [16, 34] {
            let mut ctx = Context::new(p).unwrap();
            bench(&format!("{digits} digits p{p} ab + cd"), || {
                ctx.mul_add_mul(black_box(&a), black_box(&b), black_box(&c), black_box(&d))
            });
            bench(&format!("{digits} digits p{p} ab - cd near"), || {
                ctx.mul_sub_mul(
                    black_box(&a),
                    black_box(&b),
                    black_box(&a),
                    black_box(&near),
                )
            });
        }
    }
}

/// Product division from inline factors and long coefficients.
fn rounded_product_divisions(mut operand: impl FnMut(usize, Option<u64>) -> Decimal) {
    for (n, m, k, p) in [
        (7, 7, 7, 16),
        (34, 34, 7, 34),
        (34, 34, 34, 34),
        (1024, 1024, 1024, 34),
        (10_000, 10_000, 10_000, 34),
    ] {
        let a = operand(n, None);
        let b = operand(m, None);
        let d = operand(k, None);
        let mut ctx = Context::new(p).unwrap();
        bench(&format!("{n} × {m} / {k} p{p} mul_div"), || {
            ctx.mul_div(black_box(&a), black_box(&b), black_box(&d))
        });
    }
}

/// Balanced products and shared-coefficient squares at operand precision.
fn balanced_rounded_products(mut operand: impl FnMut(usize, Option<u64>) -> Decimal) {
    for p in [2432, 3040, 4096, 9728, 14_592] {
        let a = operand(p, Some(0));
        let b = operand(p, Some(0));
        let mut ctx = Context::new(p).unwrap();
        for (rhs, operation) in [(&b, "mul"), (&a, "square")] {
            bench(&format!("{p} digits rounded {operation}"), || {
                ctx.mul(black_box(&a), black_box(rhs))
            });
            let mut scratch = numkit::Scratch::new();
            let mut out = Decimal::ZERO;
            bench(&format!("{p} digits rounded {operation} reused"), || {
                black_box(ctx.mul_into_with_scratch(
                    &mut out,
                    black_box(&a),
                    black_box(rhs),
                    &mut scratch,
                ));
            });
        }
    }
}

/// Functions at the precision of a word kernel and of the general one.
fn functions() {
    for p in [16, 34, 100] {
        let mut c = Context::new(p).unwrap();
        let x = "1.2345678901234567".parse::<Decimal>().unwrap();
        let tail = Decimal::from(40);
        bench(&format!("sin p{p}"), || c.sin(black_box(&x)));
        bench(&format!("sin_cos p{p}"), || c.sin_cos(black_box(&x)));
        bench(&format!("gamma p{p}"), || c.gamma(black_box(&x)));
        bench(&format!("erfc(40) p{p}"), || c.erfc(black_box(&tail)));
    }
}

/// Time one panel and adaptive subdivision with cheap integrands.
#[cfg(feature = "solve")]
fn kronrod_panels() {
    let limit = Decimal::new(314_159, 6);
    for p in [16, 34, 64] {
        let tolerance = Decimal::new(1, (p / 2) as i32);
        for (shape, splits) in [
            ("constant", 0),
            ("odd", 0),
            ("positive kink", 8),
            ("signed kink", 8),
        ] {
            bench(&format!("Kronrod p{p} {shape}"), || {
                Decimal::gauss_kronrod(
                    -Decimal::ONE,
                    Decimal::ONE,
                    black_box(p),
                    &tolerance,
                    splits,
                    255,
                    |cx, x| {
                        Ok(match shape {
                            "constant" => Decimal::ONE,
                            "odd" => x.clone(),
                            _ => {
                                let distance = cx.sub(x, &limit).abs();
                                if shape == "positive kink" {
                                    distance
                                } else {
                                    cx.sub(&distance, &limit)
                                }
                            }
                        })
                    },
                )
                .unwrap()
            });
        }
    }
}

/// Short square roots across the one-word and two-word kernels.
fn square_roots() {
    let digits = "9876543210123456789098765432101234567890";
    for p in [16, 18, 19, 20, 21, 34, 37, 38, 39] {
        let x: Decimal = format!("{}e-3", digits.chars().take(p).collect::<String>())
            .parse()
            .unwrap();
        let mut cx = Context::new(p).unwrap();
        bench(&format!("sqrt {p} digits p{p}"), || cx.sqrt(black_box(&x)));
    }
    let square: Decimal = "0.0400".parse().unwrap();
    let long: Decimal = format!("2.{}", "0123456789".repeat(102)).parse().unwrap();
    for p in [16, 34] {
        let mut cx = Context::new(p).unwrap();
        bench(&format!("sqrt short square p{p}"), || {
            cx.sqrt(black_box(&square))
        });
        bench(&format!("sqrt 1021 digits p{p}"), || {
            cx.sqrt_round(black_box(&long), Rounding::Ceiling)
        });
    }
}

/// Stream nearby exact products as in quadrature, solvers and model fitting.
fn streamed_dots() {
    let a = Decimal::new(1_234_567_890_123_456_789_012_345_678_901_234, 34);
    let b = Decimal::new(9_876_543_210_987_654_321_098_765_432_109_876, 34);
    let narrow = Decimal::new(220_920_591_574_480, 15);
    let fine = Decimal::new(9_876_543_210_987_654_321_098_765_432_109_876, 53);
    let sparse = Decimal::new(9_876_543_210_987_654_321_098_765_432_109_876, 1077);
    for (n, p, left, right, name) in [
        (2, 16, &narrow, &narrow, "short"),
        (2, 34, &a, &b, "close"),
        (8, 34, &a, &b, "close"),
        (64, 34, &a, &b, "close"),
        (8, 34, &a, &fine, "spread19"),
        (8, 34, &a, &sparse, "sparse"),
        (8, 70, &a, &fine, "spread19"),
    ] {
        let neg = -left;
        let cx = Context::new(p).unwrap();
        let run = || {
            let mut dot = DecimalDot::new();
            for i in 0..n {
                let (x, y) = match i % 4 {
                    0 => (left, left),
                    1 => (left, right),
                    2 => (&neg, left),
                    _ => (right, left),
                };
                dot.add_product(black_box(x), black_box(y)).unwrap();
            }
            dot
        };
        let dot = run();
        bench(&format!("finish dot {n} p{p} {name}"), || {
            black_box(&dot).finish_round(&mut black_box(cx))
        });
        bench(&format!("stream dot {n} p{p} {name}"), || {
            run().finish_round(&mut black_box(cx))
        });
    }
}

/// Binary messages of a small and of a full-width value.
fn postgres() {
    use numkit::PostgresNumeric;

    macro_rules! numeric {
        ($t:ty, $raw:expr) => {
            let x = <$t>::from_raw($raw);
            let mut out = [0; 48];
            bench(concat!(stringify!($t), " to pg"), || {
                black_box(x).write_pg_numeric(&mut out).unwrap().len()
            });
            let message = x.write_pg_numeric(&mut out).unwrap();
            bench(concat!(stringify!($t), " from pg"), || {
                <$t>::from_pg_numeric(black_box(message)).unwrap()
            });
        };
    }
    numeric!(Fixed64<2>, 123_456_789);
    numeric!(Fixed128<18>, i128::MAX / 7);
}

fn main() {
    if std::env::args().any(|arg| arg == "--streamed-dots") {
        streamed_dots();
        return;
    }
    if std::env::args().any(|arg| arg == "--square-roots") {
        square_roots();
        return;
    }
    #[cfg(feature = "solve")]
    if std::env::args().any(|arg| arg == "--kronrod-panels") {
        kronrod_panels();
        return;
    }
    let zero = [Decimal::new(0, 100_000)];
    bench("mean 0e-100000", || {
        Decimal::mean(black_box(&zero)).unwrap()
    });
    let mut wide = Context::new(10_000).unwrap();
    let a = Decimal::from(10101);
    let b = Decimal::from(11);
    let digits = "10".repeat(512);
    let large = digits.parse::<Decimal>().unwrap();
    bench("wide precision XOR", || {
        wide.xor(black_box(&a), black_box(&b))
    });
    bench("large XOR", || wide.xor(black_box(&large), black_box(&b)));
    bench("1024 digit parse", || {
        black_box(&digits).parse::<Decimal>().unwrap()
    });
    let x = Decimal::new(12345, 2);
    let y = Decimal::new(6789, 2);
    let mut c = Context::default();
    bench("123.45 to f64", || black_box(&x).to_f64());
    let tiny = Decimal::new(1, 30);
    bench("1e-30 to f64", || black_box(&tiny).to_f64());
    let tenth = Decimal::from(0.1_f64);
    let integer = Decimal::from(u128::MAX);
    bench("0.1_f64 back to f64", || black_box(&tenth).to_f64());
    bench("f32 to Decimal", || Decimal::from(black_box(0.1_f32)));
    bench("f64 to Decimal", || Decimal::from(black_box(0.1_f64)));
    bench("Decimal to u128", || {
        u128::try_from(black_box(&integer)).unwrap()
    });
    bench("Decimal to Fixed256", || {
        Fixed256::<2>::try_from(black_box(&x)).unwrap()
    });
    bench("Decimal add", || c.add(black_box(&x), black_box(&y)));
    bench("Decimal mul", || c.mul(black_box(&x), black_box(&y)));
    bench("Decimal div", || c.div(black_box(&x), black_box(&y)));
    transform_products();
    // Keep the result capacity warm in both runs. Only scratch reuse varies.
    let lhs = Decimal::from_decimal_limbs(false, &[123; 512], 0).unwrap();
    let rhs = Decimal::from_decimal_limbs(false, &[456; 512], 0).unwrap();
    let mut out = Decimal::ZERO;
    let mut exact = Context::UNLIMITED;
    bench("512 limbs mul_into", || {
        black_box(exact.mul_into(&mut out, black_box(&lhs), black_box(&rhs)));
    });
    let mut scratch = numkit::Scratch::new();
    bench("512 limbs mul_into reused", || {
        black_box(exact.mul_into_with_scratch(
            &mut out,
            black_box(&lhs),
            black_box(&rhs),
            &mut scratch,
        ));
    });
    let mut rounded = Context::new(34).unwrap();
    bench("512 limbs mul_into p34", || {
        black_box(rounded.mul_into_with_scratch(
            &mut out,
            black_box(&lhs),
            black_box(&rhs),
            &mut scratch,
        ));
    });
    #[cfg(has_allocator_api)]
    {
        let arena = std::alloc::System;
        let lhs = lhs.clone_in(&arena);
        let rhs = rhs.clone_in(&arena);
        let mut out = Decimal::zero_in(&arena);
        let mut scratch = numkit::Scratch::new_in(&arena);
        bench("512 limbs mul_into allocator", || {
            black_box(exact.mul_into_with_scratch(
                &mut out,
                black_box(&lhs),
                black_box(&rhs),
                &mut scratch,
            ));
        });
        bench("512 limbs allocator p34", || {
            black_box(rounded.mul_into_with_scratch(
                &mut out,
                black_box(&lhs),
                black_box(&rhs),
                &mut scratch,
            ));
        });
    }
    let lhs = "9876543210".repeat(100).parse::<Decimal>().unwrap();
    let digits = "1234567890".repeat(100);
    for gap in [19, 20, 500] {
        let rhs = format!("{digits}E-{gap}").parse::<Decimal>().unwrap();
        let mut ctx = Context::new(1000).unwrap();
        bench(&format!("1000 digits add gap {gap}"), || {
            ctx.add(black_box(&lhs), black_box(&rhs))
        });
        let mut out = Decimal::ZERO;
        bench(&format!("1000 digits add gap {gap} into"), || {
            black_box(ctx.add_into(&mut out, black_box(&lhs), black_box(&rhs)));
        });
    }
    // Both coefficients fill the precision. Vary signs and scales so
    // the sums exercise alignment, cancellation and rounding.
    let mut seed = 72947u64;
    let mut next = || {
        seed ^= seed << 13;
        seed ^= seed >> 7;
        seed ^= seed << 17;
        seed
    };
    let mut operand = |digits, gap: Option<u64>| {
        let mut s = String::from(if next() % 2 == 0 { "" } else { "-" });
        s.push(char::from(b'1' + (next() % 9) as u8));
        for _ in 1..digits {
            s.push(char::from(b'0' + (next() % 10) as u8));
        }
        format!("{s}E-{}", gap.unwrap_or_else(|| next() % 7))
            .parse::<Decimal>()
            .unwrap()
    };
    let addition = |name: &str, p, pairs: Vec<(Decimal, Decimal)>| {
        let mut ctx = Context::new(p).unwrap();
        let mut inputs = pairs.iter().cycle();
        bench(name, || {
            let (a, b) = inputs.next().unwrap();
            ctx.add(black_box(a), black_box(b))
        });
        let mut out = Decimal::ZERO;
        let mut inputs = pairs.iter().cycle();
        bench(&format!("{name} into"), || {
            let (a, b) = inputs.next().unwrap();
            black_box(ctx.add_into(&mut out, black_box(a), black_box(b)));
        });
    };
    for p in [16, 34, 100, 1000, 4096] {
        let pairs = (0..256)
            .map(|_| (operand(p, None), operand(p, None)))
            .collect();
        addition(&format!("{p} digits mixed add"), p, pairs);
    }
    // A five-place shift crosses the inline boundary. Keep the whole
    // sum in one case and round a wider second operand in the other.
    for (name, digits, p) in [
        ("34 digits exact add", 34, 40),
        ("34 digits unaligned add", 39, 34),
    ] {
        let pairs = (0..256)
            .map(|_| (operand(34, Some(0)), operand(digits, Some(5))))
            .collect();
        addition(name, p, pairs);
    }
    for p in [34, 37] {
        let pairs = (0..256)
            .map(|_| (operand(1024, Some(0)), operand(1024, Some(3))))
            .collect();
        addition(&format!("1024 digits mixed add p{p}"), p, pairs);
    }
    // The two 38-digit heads sum to one below halfway at p37.
    // The next digits add to ten. A later digit resolves the near tie,
    // while the exact tie requires the full sum.
    let head = "2".repeat(37);
    let tail = "0".repeat(984);
    for (name, digit) in [("near tie", 1), ("exact tie", 0)] {
        let x = format!("{head}45{digit}{tail}").parse().unwrap();
        let y = format!("{head}05{digit}{tail}0e-1").parse().unwrap();
        addition(&format!("1024 digits {name} p37"), 37, vec![(x, y)]);
    }
    let mut xs = vec![Decimal::ONE; 1000];
    xs[0] = "8".repeat(4096).parse().unwrap();
    bench("4096 digit sum + 999 ones", || {
        black_box(&xs).iter().sum::<Decimal>()
    });
    // Both divisor coefficients are odd. If the coefficient ratio is
    // nonintegral, only the one ending in five can terminate.
    for p in [16, 34] {
        for last in [3u8, 5] {
            let pairs = (0..256)
                .map(|_| {
                    let y = operand(p - 1, None);
                    let n = y.coefficient() * 10u8 + last;
                    let y = Decimal::from_parts(y.is_sign_negative(), n, y.exponent()).unwrap();
                    (operand(p, None), y)
                })
                .collect::<Vec<_>>();
            let mut ctx = Context::new(p).unwrap();
            let mut inputs = pairs.iter().cycle();
            bench(&format!("{p} digits div, ends in {last}"), || {
                let (a, b) = inputs.next().unwrap();
                ctx.div(black_box(a), black_box(b))
            });
        }
    }
    for (p, digits) in [(16, 16), (34, 34), (16, 1024), (34, 1024), (34, 10_000)] {
        let coefficient = |sample: &str| sample.chars().cycle().take(digits).collect::<String>();
        let a = coefficient("9081726354").parse::<Decimal>().unwrap();
        let b = format!("-{}e-3", coefficient("6283145970"))
            .parse::<Decimal>()
            .unwrap();
        let mut ctx = Context::new(p).unwrap();
        bench(&format!("{digits} digits hypot p{p}"), || {
            ctx.hypot(black_box(&a), black_box(&b))
        });
    }
    // A changing accumulator keeps its width throughout each run.
    let mut accumulator = large.clone();
    bench("1024 digit += 1", || {
        accumulator += black_box(&Decimal::ONE);
        black_box(&accumulator);
    });
    for (p, text) in [
        (34, "8".repeat(34)),
        (38, "8".repeat(39)),
        (34, "8".repeat(1024)),
        (34, format!("{}{}", "8".repeat(34), "0".repeat(9966))),
        (1024, "8".repeat(10_000)),
    ] {
        let x = text.parse::<Decimal>().unwrap();
        let label = format!("{} digits round p{p}", text.len());
        let mut ctx = Context::new(p).unwrap();
        let mut out = Decimal::ZERO;
        bench(&label, || ctx.round(black_box(&x)));
        bench(&format!("{label} into"), || {
            black_box(ctx.round_into(&mut out, black_box(&x)));
        });
    }
    let numerator = "9876543210".repeat(102).parse::<Decimal>().unwrap();
    let divisor = "1234567890".repeat(51).parse::<Decimal>().unwrap();
    let mut large_ctx = Context::new(1200).unwrap();
    bench("large display", || black_box(&numerator).to_string());
    bench("large digits", || black_box(&numerator).digits());
    bench("large div_rem", || {
        large_ctx.div_rem(black_box(&numerator), black_box(&divisor))
    });
    bench("large rem_near", || {
        large_ctx.rem_near(black_box(&numerator), black_box(&divisor))
    });
    let one = Decimal::from(1);
    let large = Decimal::from(numkit::BigUint::from(2u8).pow(512));
    for (name, divisor) in [
        ("small", Decimal::from(8)),
        ("repeating", Decimal::from(3)),
        ("2^512", large.clone()),
        ("3 * 2^512", &large * &Decimal::from(3)),
    ] {
        let mut exact = Context::UNLIMITED;
        bench(&format!("exact div {name}"), || {
            black_box(&one).checked_div_exact(black_box(&divisor))
        });
        bench(&format!("unlimited div {name}"), || {
            exact.div(black_box(&one), black_box(&divisor))
        });
    }
    for (name, re, im, p) in [
        ("short", "123.4567", "-98.7654", 16),
        ("axis", "0", "-123.4567", 16),
        (
            "34 digits",
            "1234567890123456789012345678901234",
            "-9876543210987654321098765432109876e-2",
            34,
        ),
        ("distant", "123456.78", "9.87654e-300", 34),
    ] {
        let z = numkit::Complex::new(re.parse::<Decimal>().unwrap(), im.parse().unwrap());
        let mut ctx = Context::new(p).unwrap();
        bench(&format!("complex abs {name} p{p}"), || {
            black_box(&z).abs_with(&mut ctx).unwrap()
        });
    }
    let re = "1234567890".repeat(102).parse::<Decimal>().unwrap();
    let im = "9876543210".repeat(102).parse().unwrap();
    let z = numkit::Complex::new(re, im);
    let mut ctx = Context::new(34).unwrap();
    bench("complex abs 1020 digits p34", || {
        black_box(&z).abs_with(&mut ctx).unwrap()
    });
    bench("Decimal parse", || {
        black_box("-123456789.12500").parse::<Decimal>().unwrap()
    });
    bench("Decimal display", || black_box(&x).to_string());
    for p in [34, 128, 1024] {
        let mut ctx = Context::new(p).unwrap();
        let a = "7".repeat(p).parse::<Decimal>().unwrap();
        let b = "1234567890123456".parse::<Decimal>().unwrap();
        bench(&format!("{p} digits mul"), || {
            ctx.mul(black_box(&a), black_box(&b))
        });
        bench(&format!("{p} digits div"), || {
            ctx.div(black_box(&a), black_box(&b))
        });
    }
    // Include two cuts beyond the decimal128 table and a 39-place cut that
    // needs the wider kernel even with a 37-digit result.
    for (a, b, p) in [
        (35, 35, 35),
        (36, 36, 36),
        (37, 37, 37),
        (38, 38, 38),
        (35, 36, 34),
        (35, 37, 34),
        (38, 16, 38),
        (38, 38, 37),
    ] {
        let x = "7".repeat(a).parse::<Decimal>().unwrap();
        let y = "8".repeat(b).parse::<Decimal>().unwrap();
        let mut ctx = Context::new(p).unwrap();
        bench(&format!("{a} × {b} digits mul p{p}"), || {
            ctx.mul(black_box(&x), black_box(&y))
        });
    }

    macro_rules! ieee {
        ($t:ty) => {
            let a = "12345678901234.56".parse::<$t>().unwrap();
            let b = "65432109876543.21".parse::<$t>().unwrap();
            bench(concat!(stringify!($t), " add"), || {
                black_box(a) + black_box(b)
            });
            bench(concat!(stringify!($t), " div"), || {
                black_box(a) / black_box(b)
            });
        };
    }
    ieee!(Bid64);
    ieee!(Bid128);
    let same = vec![Bid256::ONE; 1024];
    bench("Bid256 same scale mean", || {
        Bid256::mean_round(black_box(&same), Rounding::HalfEven).unwrap()
    });
    let large: Vec<Bid256> = (0..1024)
        .map(|i| {
            Bid256::parse_quantum(&format!("{}e-2", u128::MAX - i * 17))
                .unwrap()
                .with_sign(i % 3 == 1)
        })
        .collect();
    bench("Bid256 128-bit mean", || {
        Bid256::mean_round(black_box(&large), Rounding::HalfEven).unwrap()
    });
    let mut wide: Vec<Bid256> = (0..1024)
        .map(|i| format!("1e{}", i * 600).parse().unwrap())
        .collect();
    bench("Bid256 wide mean", || {
        Bid256::mean(black_box(&wide)).unwrap()
    });
    wide.push(-*wide.last().unwrap());
    bench("Bid256 cancel high mean", || {
        Bid256::mean(black_box(&wide)).unwrap()
    });
    macro_rules! fixed {
        ($t:ty) => {
            let a = "123.45".parse::<$t>().unwrap();
            let b = "67.89".parse::<$t>().unwrap();
            bench(concat!(stringify!($t), " add"), || {
                black_box(a).checked_add(black_box(b)).unwrap()
            });
            bench(concat!(stringify!($t), " mul"), || {
                black_box(a)
                    .checked_mul(black_box(b), Rounding::HalfEven)
                    .unwrap()
            });
            bench(concat!(stringify!($t), " div"), || {
                black_box(a)
                    .checked_div(black_box(b), Rounding::HalfEven)
                    .unwrap()
            });
        };
    }
    fixed!(Fixed64<2>);
    fixed!(Fixed96<2>);
    fixed!(Fixed128<2>);
    let a = "123.45".parse::<DotNetDecimal>().unwrap();
    let b = "67.89".parse().unwrap();
    bench("DotNetDecimal add", || {
        black_box(a).checked_add(black_box(b)).unwrap()
    });
    bench("DotNetDecimal div", || {
        black_box(a).checked_div(black_box(b)).unwrap()
    });
    bench("DotNetDecimal div large", || {
        black_box(DotNetDecimal::new(false, DotNetDecimal::MAX_COEFFICIENT, 0).unwrap())
            .checked_div(black_box(b))
            .unwrap()
    });
    let half = "0.5".parse().unwrap();
    bench("DotNetDecimal mul", || {
        black_box(a).checked_mul(black_box(b)).unwrap()
    });
    bench("DotNetDecimal mul exact", || {
        black_box(a).checked_mul_exact(black_box(half)).unwrap()
    });
    let third = format!("7.{}", "3".repeat(60)).parse::<Decimal>().unwrap();
    bench("DotNetDecimal round_from", || {
        DotNetDecimal::round_from(black_box(&third), Rounding::HalfEven).unwrap()
    });
    let a = "1234567890.123456789".parse::<Fixed96<9>>().unwrap();
    bench("Fixed96<9> mul wide", || {
        black_box(a)
            .checked_mul(black_box(a), Rounding::HalfEven)
            .unwrap()
    });
    long_product_pairs(&mut operand);
    balanced_rounded_products(&mut operand);
    rounded_products(&mut operand);
    rounded_product_divisions(operand);
    widths();
    equal_scale_sums();
    interval_corners();
    functions();
    square_roots();
    postgres();
}

/// Large exact products with short and recursive cyclic repair.
fn transform_products() {
    for n in [863, 1086, 1285] {
        let a = Decimal::from_decimal_limbs(false, &vec![9_871_263_514_054_239_518; n], 0).unwrap();
        let b = Decimal::from_decimal_limbs(false, &vec![7_209_848_164_850_235_761; n], 0).unwrap();
        let mut exact = Context::UNLIMITED;
        let mut out = Decimal::ZERO;
        let mut scratch = numkit::Scratch::new();
        bench(&format!("{n} limbs mul_into"), || {
            black_box(exact.mul_into(&mut out, black_box(&a), black_box(&b)));
        });
        bench(&format!("{n} limbs mul_into reused"), || {
            black_box(exact.mul_into_with_scratch(
                &mut out,
                black_box(&a),
                black_box(&b),
                &mut scratch,
            ));
        });
        let mut ctx = Context::new(38 * n).unwrap();
        let two = Decimal::from(2);
        bench(&format!("{n} limbs pow 2"), || {
            ctx.pow(black_box(&a), black_box(&two))
        });
    }
}
