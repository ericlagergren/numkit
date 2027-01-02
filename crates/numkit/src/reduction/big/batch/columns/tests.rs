//! Differential, integer-oracle and performance checks for shared columns.

use core::hint::black_box;
use std::time::Instant;

use num_bigint::BigInt;

use super::{
    super::tests::{MODES, compare, streaming},
    B, Column, MAX_BUDGET, MAX_SPREAD, MAX_WORDS, MIN_PRODUCTS, Window, finish, try_dot,
};
use crate::{Coeff, Context, ConversionError, Decimal, DecimalDot, Rounding, Small, Status};

/// Produce mixed signs and decimal widths with a deterministic xorshift.
fn operands(pairs: usize, digits: usize, spread: u64) -> (Vec<Decimal>, Vec<Decimal>) {
    let mut state = 0xef52_13a5_d312_9d63u64;
    let mut next = || {
        state ^= state << 13;
        state ^= state >> 7;
        state ^= state << 17;
        state
    };
    let make = |digits: usize, exp: i64, next: &mut dyn FnMut() -> u64| {
        let width = digits.div_ceil(19);
        let top = 10u64.pow(((digits - 1) % 19) as u32);
        let mut limbs = Vec::with_capacity(width);
        limbs.extend((1..width).map(|_| next() % B as u64));
        limbs.push(top + next() % (9 * top));
        Decimal::raw(next() & 1 == 0, Coeff::pack(limbs), exp)
    };
    (0..pairs)
        .map(|i| {
            let places = if i + 1 == pairs {
                spread
            } else {
                i as u64 % (spread + 1)
            };
            // Products straddle the boundary between sparse bins at -512.
            // The operands' individual exponents are far apart.
            (
                make(digits, 10_000 + places as i64 - 513, &mut next),
                make(digits, -10_000, &mut next),
            )
        })
        .unzip()
}

/// Accumulate the mathematical integer independently at the exact quantum.
fn integer_dot(x: &[Decimal], y: &[Decimal], exponent: i64) -> BigInt {
    let signed = |v: &Decimal| {
        let n = BigInt::from(v.coefficient());
        if v.neg { -n } else { n }
    };
    x.iter()
        .zip(y)
        .map(|(a, b)| {
            let offset = (a.exp + b.exp - exponent) as u32;
            signed(a) * signed(b) * BigInt::from(10u8).pow(offset)
        })
        .sum()
}

#[test]
fn decimal_columns_match_integer_dot() -> Result<(), Box<dyn std::error::Error>> {
    // Exercise every residual across three whole-column offsets. A final zero
    // lowers the preferred exponent by one and the unmatched tail is ignored.
    let (mut x, mut y) = operands(128, 19 * MAX_WORDS, MAX_SPREAD - 1);
    let (small, _) = operands(13, 45, 0);
    for (a, b) in x.iter_mut().skip(1).step_by(5).zip(small) {
        a.coeff = b.coeff;
    }
    x.push(Decimal::raw(true, Small(0), -10_514));
    y.push(Decimal::raw(false, Small(9), 10_000));
    x.push(Decimal::INFINITY);
    let got = try_dot(&x, &y, Rounding::HalfEven).ok_or("ineligible input")?;
    assert_eq!(got.exp, -514);
    let n = BigInt::from(got.coefficient());
    assert_eq!(if got.neg { -n } else { n }, integer_dot(&x, &y, got.exp));
    for mode in MODES {
        for cx in [
            Context::UNLIMITED,
            Context::new(34)?,
            Context::new(13)?.with_exponents(-30, 30)?.with_clamp(true),
        ] {
            compare(&x, &y, cx.with_rounding(mode));
        }
    }
    for a in x.iter_mut().take(y.len()) {
        a.exp -= 110;
    }
    for mode in MODES {
        let tiny = Context::new(13)?
            .with_exponents(-30, 30)?
            .with_rounding(mode);
        compare(&x, &y, tiny);
    }
    Ok(())
}

#[test]
fn decimal_columns_preserve_zero_sign_and_quantum() -> Result<(), Box<dyn std::error::Error>> {
    let factor = Decimal::raw(false, Coeff::pack(vec![0, 0, 7]), 0);
    let (mut x, mut y) = (
        vec![factor.clone(); MIN_PRODUCTS],
        vec![factor.clone(); MIN_PRODUCTS],
    );
    for negative in x.iter_mut().step_by(2) {
        negative.neg = true;
    }
    x.push(Decimal::raw(true, Small(0), -19));
    y.push(factor.clone());
    for mode in [Rounding::HalfEven, Rounding::Floor] {
        let got = try_dot(&x, &y, mode).ok_or("ineligible cancellation")?;
        assert!(got.is_zero());
        assert_eq!(got.neg, mode == Rounding::Floor);
        assert_eq!(got.exp, -19);
        compare(&x, &y, Context::new(2)?.with_rounding(mode));
    }
    x.push(factor.clone());
    y.push(factor);
    let mut cx = Context::new(2)?;
    let got = DecimalDot::round_slices(&x, &y, &mut cx)?;
    assert!(got.total_cmp(&Decimal::raw(false, Small(49), 76)).is_eq());
    assert_eq!(cx.status(), Status::ROUNDED);
    compare(&x, &y, Context::UNLIMITED);
    Ok(())
}

#[test]
fn decimal_columns_keep_low_digits_after_cancellation() -> Result<(), Box<dyn std::error::Error>> {
    let one = Decimal::raw(false, Coeff::pack(vec![0, 0, 4]), 0);
    let mut x = vec![one.clone(); MIN_PRODUCTS];
    let mut y = vec![one.clone(); MIN_PRODUCTS];
    for negative in x.iter_mut().step_by(2) {
        negative.neg = true;
    }
    // 25 × 10^38 times 5 × 10^38 = 1.25e78.
    x.push(Decimal::raw(false, Coeff::pack(vec![0, 0, 25]), 0));
    y.push(Decimal::raw(false, Coeff::pack(vec![0, 0, 5]), 0));
    let mut tied = Context::new(2)?;
    let mut above = tied;
    let got = DecimalDot::round_slices(&x, &y, &mut tied)?;
    assert!(got.total_cmp(&Decimal::raw(false, Small(12), 77)).is_eq());
    x.push(Decimal::raw(false, one.coeff.clone(), -(MAX_SPREAD as i64)));
    y.push(one);
    assert!(try_dot(&x, &y, Rounding::HalfEven).is_some());
    let got = DecimalDot::round_slices(&x, &y, &mut above)?;
    assert!(got.total_cmp(&Decimal::raw(false, Small(13), 77)).is_eq());
    compare(&x, &y, Context::new(2)?);
    Ok(())
}

#[test]
fn decimal_columns_normalize_at_budget_limit() {
    let positive = Column::bias(MAX_BUDGET * (B - 1));
    let mut negative = Column::ZERO;
    negative.add::<true>(positive.low);
    negative.high = negative.high.wrapping_sub(positive.high);
    for (raw, neg) in [([positive; 3], false), ([negative; 3], true)] {
        let window = Window {
            exponent: -19,
            columns: 3,
            signs: 3,
            carry: B * MAX_BUDGET,
        };
        let got = finish(&raw, window, Rounding::HalfEven);
        let k = BigInt::from(MAX_BUDGET);
        let b = BigInt::from(B);
        let limb = BigInt::from(B - 1);
        let expected = k * &limb * &limb * (&b * &b + b + BigInt::from(1));
        assert_eq!(got.exp, -19);
        assert_eq!(got.neg, neg);
        assert_eq!(BigInt::from(got.coefficient()), expected);
    }
}

#[test]
fn decimal_columns_decline_unsupported_inputs() -> Result<(), Box<dyn std::error::Error>> {
    let mode = Rounding::HalfEven;
    let (x, y) = operands(MIN_PRODUCTS - 1, 57, 0);
    assert!(try_dot(&x, &y, mode).is_none());
    compare(&x, &y, Context::new(34)?);

    let (x, y) = operands(MIN_PRODUCTS, 19 * MAX_WORDS + 1, 0);
    assert!(try_dot(&x, &y, mode).is_none());
    compare(&x, &y, Context::new(34)?);

    let (mut x, mut y) = operands(2 * MIN_PRODUCTS, 57, 0);
    x.push(Decimal::raw(false, Small(0), -513 - MAX_SPREAD as i64 - 1));
    y.push(Decimal::ONE);
    assert!(try_dot(&x, &y, mode).is_none());
    compare(&x, &y, Context::new(34)?);

    if let Some(last) = x.last_mut() {
        *last = Decimal::INFINITY;
    }
    let mut cx = Context::new(34)?;
    assert!(try_dot(&x, &y, mode).is_none());
    assert_eq!(
        DecimalDot::round_slices(&x, &y, &mut cx),
        Err(ConversionError::NonFinite)
    );
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
#[ignore = "measure in release mode with --ignored --nocapture"]
fn bench_decimal_dot_columns() -> Result<(), Box<dyn std::error::Error>> {
    for (pairs, digits, spread) in [
        (8, 57, 0),
        (16, 40, 0),
        (16, 57, 0),
        (16, 57, 18),
        (16, 128, 38),
        (64, 57, 38),
        (64, 128, 0),
        (64, 128, 38),
        (256, 57, 0),
        (256, 57, 38),
        (256, 57, 55),
        (256, 128, 0),
        (256, 128, 38),
        (256, 128, 55),
        (256, 256, 0),
        (256, 256, 38),
        (256, 512, 0),
        (256, 57, MAX_SPREAD + 1),
    ] {
        let (mut x, y) = operands(pairs, digits, spread);
        for a in &mut x {
            // Keep the products in one sparse bin for the timing comparison.
            a.exp += 512;
        }
        let cx = Context::new(34)?;
        compare(&x, &y, cx);
        let repetitions = (32_768 / pairs).max(16);
        let measure = |batch| -> Result<f64, ConversionError> {
            let start = Instant::now();
            for _ in 0..repetitions {
                let mut cx = cx;
                let got = if batch {
                    DecimalDot::round_slices(black_box(&x), black_box(&y), &mut cx)?
                } else {
                    streaming(black_box(&x), black_box(&y), &mut cx)?
                };
                let _ = black_box((got, cx.status()));
            }
            Ok(start.elapsed().as_secs_f64() / repetitions as f64)
        };
        let mut ratios = [0.0; 11];
        let mut batch_us = [0.0; 11];
        for (trial, (ratio, duration)) in ratios.iter_mut().zip(&mut batch_us).enumerate() {
            let (fast, stream) = if trial % 2 == 0 {
                (measure(true)?, measure(false)?)
            } else {
                let stream = measure(false)?;
                (measure(true)?, stream)
            };
            *ratio = stream / fast;
            *duration = fast * 1e6;
        }
        ratios.sort_by(f64::total_cmp);
        batch_us.sort_by(f64::total_cmp);
        if let (Some(median), Some(us)) = (ratios.get(5), batch_us.get(5)) {
            println!(
                "{pairs:3} pairs {digits:3} digits, spread {spread:2}  {:5}  {us:7.2} µs  {median:5.2}×",
                if try_dot(&x, &y, Rounding::HalfEven).is_some() {
                    "yes"
                } else {
                    "no"
                },
            );
        }
    }
    Ok(())
}
