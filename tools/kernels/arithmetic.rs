//! Paired end-to-end probes for word kernels and persistent scratch.
use super::{bb, measure, next};
use numkit::{Bid128, Context, Decimal, DecimalUint, Scratch};

pub(super) fn elementary() {
    for p in [7, 16, 34, 70, 100, 256, 1024] {
        let mut ctx = Context::new(p).unwrap();
        let cycles = match p {
            ..=70 => 512,
            ..=100 => 32,
            ..=256 => 4,
            _ => 1,
        };
        for x in ["0.125", "1.25", "4", "8", "12", "16", "40"] {
            let a = x.parse::<Decimal>().unwrap();
            measure(&format!("erfc-{x}-p{p}"), &[&a], cycles, |v| ctx.erfc(v));
            if x == "0.125" || x == "4" {
                measure(&format!("erf-{x}-p{p}"), &[&a], cycles, |v| ctx.erf(v));
            }
        }
        let x = "1.2345678901234567".parse::<Decimal>().unwrap();
        for name in ["exp", "ln", "sin", "atan", "gamma"] {
            measure(&format!("{name}-p{p}"), &[&x], cycles, |v| match name {
                "exp" => ctx.exp(v),
                "ln" => ctx.ln(v),
                "sin" => ctx.sin(v),
                "atan" => ctx.atan(v),
                _ => ctx.gamma(v),
            });
        }
    }
    for x in ["0.5", "4", "10", "40"] {
        let a = x.parse::<Bid128>().unwrap();
        measure(&format!("bid128-erfc-{x}"), &[a], 128, |v| v.try_erfc());
        measure(&format!("bid128-const-erfc-{x}"), &[a], 32, |v| {
            v.const_try_erfc()
        });
    }
}

fn input(s: &mut u128, n: usize) -> Decimal {
    let words: Vec<_> = (0..n)
        .map(|_| next(s) as u64 % (DecimalUint::RADIX - 1) + 1)
        .collect();
    Decimal::from_decimal_limbs(false, &words, 0).unwrap()
}

pub(super) fn products(s: &mut u128) {
    let mut ctx = Context::UNLIMITED;
    for n in [512, 1024, 2048, 4096, 8192, 8307, 10240, 10241] {
        let a = input(s, n);
        for ratio in [1, 2, 4, 8, 16, 64] {
            if n * ratio > 65536 {
                break;
            }
            let b = input(s, n * ratio);
            let want = ctx.mul(&a, &b);
            let mut scratch = Scratch::new();
            let mut out = Decimal::ZERO;
            measure(
                &format!("warm-{n}x{ratio}"),
                &[(&a, &b)],
                (8192 / (n * ratio)).max(1),
                |(x, y)| {
                    ctx.mul_into_with_scratch(&mut out, x, y, &mut scratch);
                    out.exponent()
                },
            );
            assert_eq!(out, want);
            if ratio == 1 && n <= 4096 {
                for k in [1, 2, 4, 8, 16] {
                    measure(&format!("batch-{n}-{k}"), &[(&a, &b)], 1, |(x, y)| {
                        let mut scratch = Scratch::new();
                        let mut out = Decimal::ZERO;
                        for _ in 0..k {
                            bb(ctx.mul_into_with_scratch(&mut out, x, y, &mut scratch));
                        }
                        out
                    });
                }
            }
        }
    }
}

pub(super) fn divisions(s: &mut u128) {
    for (n, windows) in [(2047, 4), (2048, 4), (2049, 4), (4096, 1), (4096, 8)] {
        let a = input(s, n);
        let b = input(s, n);
        let c = input(s, n);
        let mut ctx = Context::new(n * windows * 19).unwrap();
        for k in [1, 2, 4, 8, 16, 64] {
            if k > 8 && n != 2048 {
                continue;
            }
            for mixed in [false, true] {
                measure(
                    &format!("div-{n}-{windows}-{k}-{mixed}"),
                    &[(&a, &b, &c)],
                    1,
                    |(x, y, z)| {
                        let mut scratch = Scratch::new();
                        let mut out = Decimal::ZERO;
                        for i in 0..k {
                            bb(ctx.div_into_with_scratch(
                                &mut out,
                                x,
                                if mixed && i % 2 == 1 { z } else { y },
                                &mut scratch,
                            ));
                        }
                        out
                    },
                );
            }
        }
    }
}

/// Cache pressure, varying sizes, and plan retention have different costs.
pub(super) fn reuse(s: &mut u128) {
    let mut ctx = Context::UNLIMITED;
    let mut sweep = vec![0u8; 128 << 20];
    let mut scratch = Scratch::new();
    let mut out = Decimal::ZERO;
    let inputs: Vec<_> = [512, 1024, 4096, 8192, 10241, 10240, 8307, 2048]
        .into_iter()
        .map(|n| (n, input(s, n), input(s, n)))
        .collect();
    for (n, a, b) in &inputs {
        let want = ctx.mul(a, b);
        super::measure_after(
            &format!("cold-{n}"),
            &[(a, b)],
            1,
            || {
                for x in sweep.iter_mut().step_by(64) {
                    *x = x.wrapping_add(1);
                }
                bb(&sweep);
            },
            |(x, y)| {
                ctx.mul_into_with_scratch(&mut out, x, y, &mut scratch);
                out.exponent()
            },
        );
        assert_eq!(out, want);
    }
    let addend = Decimal::ONE;
    measure("mixed-fma-scratch", &[()], 2, |()| {
        for (_, a, b) in &inputs {
            bb(ctx.fma_into_with_scratch(&mut out, bb(a), bb(b), &addend, &mut scratch));
        }
        out.exponent()
    });
    for (_, a, b) in &inputs {
        ctx.fma_into_with_scratch(&mut out, a, b, &addend, &mut scratch);
        assert_eq!(out, ctx.fma(a, b, &addend));
    }
    #[cfg(count)]
    {
        use std::sync::atomic::Ordering::Relaxed;
        let before = super::counter::LIVE.load(Relaxed);
        drop(scratch);
        let bytes = before - super::counter::LIVE.load(Relaxed);
        eprintln!("mixed-fma-scratch retained {bytes} bytes excluding the destination");
    }
}
