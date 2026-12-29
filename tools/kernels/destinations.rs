//! Time the public destination API, including setup for every fresh batch.
#[cfg(count)]
use std::sync::atomic::Ordering::Relaxed;

use numkit::{Context, Decimal, DecimalUint};

#[cfg(count)]
use super::counter;
use super::{bb, measure, measure_after, next};

fn input(seed: &mut u128, n: usize) -> Decimal {
    let words: Vec<_> = (0..n)
        .map(|_| next(seed) as u64 % (DecimalUint::RADIX - 1) + 1)
        .collect();
    Decimal::from_decimal_limbs(false, &words, 0).unwrap()
}

pub(super) fn run(seed: &mut u128) {
    #[cfg(count)]
    {
        // An exact large ratio should never need a precision-sized dividend.
        let x = Decimal::from_decimal_limbs(false, &[0, 0, 10], 0).unwrap();
        let mut ctx = Context::new(4096).unwrap();
        let mut out = Decimal::ZERO;
        let baseline = counter::LIVE.load(Relaxed);
        counter::PEAK.store(baseline, Relaxed);
        assert_eq!(ctx.div_into(&mut out, &x, &x), &Decimal::ONE);
        assert!(counter::PEAK.load(Relaxed) - baseline < 4096 / 19 * size_of::<u64>());
    }
    let mut ctx = Context::UNLIMITED;
    let mut sweep = vec![0u8; 128 << 20];
    // Write one byte per line. A read-only scan could revisit the same zero page.
    let mut cool = || {
        for byte in sweep.iter_mut().step_by(64) {
            *byte = byte.wrapping_add(1);
        }
        bb(&sweep);
    };
    for n in [512usize, 1024, 4096, 8192, 10241] {
        let (a, b) = (input(seed, n), input(seed, n));
        let pair = [(&a, &b)];
        let reps = (4096 / n).max(1);
        let want = ctx.mul(&a, &b);
        for count in [1, 2, 4, 8, 16] {
            measure(
                &format!("batch-{n}-{count}"),
                &pair,
                (reps / count).max(1),
                |(x, y)| {
                    let mut out = Decimal::ZERO;
                    for _ in 0..count {
                        bb(ctx.mul_into(&mut out, bb(x), bb(y)));
                    }
                    out
                },
            );
        }
        #[cfg(count)]
        let baseline = counter::LIVE.load(Relaxed);
        let mut out = Decimal::ZERO;
        assert_eq!(ctx.mul_into(&mut out, &a, &b), &want);
        measure(&format!("warm-{n}"), &pair, reps, |(x, y)| {
            ctx.mul_into(&mut out, x, y);
            out.exponent()
        });
        assert_eq!(out, want);
        measure_after(&format!("cold-{n}"), &pair, 1, &mut cool, |(x, y)| {
            ctx.mul_into(&mut out, x, y);
            out.exponent()
        });
        assert_eq!(out, want);
        drop(out);
        #[cfg(count)]
        assert_eq!(baseline, counter::LIVE.load(Relaxed));
        measure(&format!("return-{n}"), &pair, reps, |(x, y)| ctx.mul(x, y));
        assert!(ctx.status().is_empty());
    }
    // Reuse one destination across full and cyclic transforms of varying widths.
    let mixed: Vec<_> = [512, 1024, 1025, 1281, 1024, 1280, 512, 513]
        .map(|n| (input(seed, n), input(seed, n)))
        .into();
    let mut out = Decimal::ZERO;
    for (x, y) in &mixed {
        let want = ctx.fma(x, y, &Decimal::ONE);
        assert_eq!(ctx.fma_into(&mut out, x, y, &Decimal::ONE), &want);
    }
    measure("mixed-fma", &[mixed.as_slice()], 2, |pairs| {
        for (x, y) in pairs {
            bb(ctx.fma_into(&mut out, x, y, &Decimal::ONE));
        }
        out.exponent()
    });
    assert!(ctx.status().is_empty());
}
