//! Decimal input, rounding, enclosures and independent reference checks.
#![cfg(feature = "apd")]

use numkit::{BigUint, Context, Decimal, DecimalUint, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn pi_storage_trap_is_distinct_from_invalid_input() {
    let mut cx = Context::UNLIMITED.with_traps(Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::INEXACT);
    for _ in 0..2 {
        assert_eq!(cx.checked(|c| c.pi()), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(cx.status(), Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    }
    let mut cx = Context::DEFAULT.with_traps(Status::INSUFFICIENT_STORAGE);
    assert!(cx.checked(|c| c.sqrt(&Decimal::from(-1))).unwrap().is_nan());
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
}

#[test]
fn decimal_contract_grid() -> Test {
    for digits in [1, 2, 16, 34, 38, 39, 70, 71, 128, 256] {
        for sign in ["", "-"] {
            for exp in [-384, -1, 0, 384] {
                let s = format!("{sign}{}e{exp}", "9".repeat(digits));
                let x: Decimal = s.parse()?;
                let mut cx = Context::new(digits)?;
                let parsed = cx.parse(&s);
                assert!(parsed.total_cmp(&x).is_eq(), "{s}");
                assert_eq!(cx.status(), Status::EMPTY, "{s}");
                let y: Decimal = x.to_string().parse()?;
                assert!(x.total_cmp(&y).is_eq());
                let mut exact = Context::UNLIMITED;
                assert!(exact.sub(&x, &x).is_zero());
                assert_eq!(exact.mul(&x, &Decimal::ONE), x);
                assert_eq!(exact.status(), Status::EMPTY);
            }
        }
    }
    for mode in [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Down,
        Rounding::Up,
        Rounding::Floor,
        Rounding::Ceiling,
        Rounding::ZeroFiveUp,
    ] {
        let mut cx = Context::new(2)?.with_rounding(mode);
        let mut last = cx.round(&Decimal::new(-1101, 3));
        for n in -1100..=1100 {
            let x = Decimal::new(n, 3);
            let next = cx.round(&x);
            assert!(last <= next, "{mode:?} at {x}");
            last = next;
        }
    }
    Ok(())
}

#[test]
fn inline_exact_arithmetic_preserves_quantum_and_status() -> Test {
    let mut cx = Context::new(2)?
        .with_exponents(-2, 2)?
        .with_clamp(true)
        .with_rounding(Rounding::Floor);
    cx.raise(Status::DIVISION_BY_ZERO);
    let a = Decimal::new(24, 2);
    let b = Decimal::new(12, 2);
    for (result, expected) in [
        (cx.add(&a, &b), Decimal::new(36, 2)),
        (cx.sub(&a, &a), Decimal::new(0, 2).with_sign(true)),
        (cx.mul(&a, &Decimal::from(-2)), Decimal::new(-48, 2)),
        (
            cx.div(&Decimal::new(120, 2), &Decimal::new(-4, 1)),
            Decimal::new(-30, 1),
        ),
    ] {
        assert!(
            result.total_cmp(&expected).is_eq(),
            "{result} != {expected}"
        );
    }
    assert_eq!(cx.status(), Status::DIVISION_BY_ZERO);
    Ok(())
}

#[test]
fn inline_arithmetic_obeys_rounding_and_exponent_limits() -> Test {
    let mut cx = Context::new(2)?.with_exponents(-2, 2)?.with_clamp(true);
    let sum = cx.add(&Decimal::from(50), &Decimal::from(50));
    assert!(sum.total_cmp(&Decimal::new(10, -1)).is_eq());
    assert_eq!(cx.clear_status(), Status::ROUNDED);

    let product = cx.mul(&Decimal::new(1, 3), &Decimal::from(2));
    assert!(product.total_cmp(&Decimal::new(2, 3)).is_eq());
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);

    let quotient = cx.div(&Decimal::new(60, -2), &Decimal::from(10));
    assert!(quotient.total_cmp(&Decimal::new(60, -1)).is_eq());
    assert_eq!(cx.clear_status(), Status::CLAMPED);

    let quotient = cx.div(&Decimal::from(-1250), &Decimal::from(10));
    assert!(quotient.total_cmp(&Decimal::new(-12, -1)).is_eq());
    assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn inline_carry_rounds_once_and_preserves_flags() -> Test {
    for precision in [1, 2, 16, 34, 37] {
        let edge = 10u128.pow(precision as u32 + 1);
        for sign in [false, true] {
            for n in [edge - 10, edge - 6, edge - 5, edge - 1, edge] {
                let exact = Decimal::from(n).with_sign(sign);
                let a = Decimal::from(n / 2).with_sign(sign);
                let b = Decimal::from(n - n / 2).with_sign(sign);
                for mode in [
                    Rounding::HalfEven,
                    Rounding::HalfDown,
                    Rounding::Floor,
                    Rounding::Ceiling,
                    Rounding::ZeroFiveUp,
                ] {
                    let mut cx = Context::new(precision)?.with_rounding(mode);
                    cx.raise(Status::LOST_DIGITS);
                    let mut reference = cx;
                    let expected = reference.round(&exact);
                    let sum = cx.add(&a, &b);
                    assert!(sum.total_cmp(&expected).is_eq(), "{n} {precision} {mode:?}");
                    assert_eq!(cx.status(), reference.status());
                }
            }
        }
    }
    Ok(())
}

#[test]
fn mixed_inline_rounds_the_exact_sum() -> Test {
    let modes = [
        Rounding::HalfEven,
        Rounding::HalfUp,
        Rounding::HalfDown,
        Rounding::HalfCeiling,
        Rounding::HalfFloor,
        Rounding::Down,
        Rounding::Up,
        Rounding::Ceiling,
        Rounding::Floor,
        Rounding::ZeroFiveUp,
    ];
    let promoted = Decimal::from(BigUint::from(10u8).pow(40));
    for (precision, coarse, fine, subtract) in [
        (1, "1", "0.9", true),
        (1, "1", "0.05", true),
        (3, "100", "99.9", true),
        (3, "100", "0.10", true),
        (3, "100", "0.049", true),
        (3, "100", "0.050", true),
        (3, "100", "0.051", true),
        (3, "105", "0.10", true),
        (3, "105", "0.10", false),
        (3, "999", "5.99", false),
        (3, "999", "6.00", false),
        (3, "999", "6.01", false),
        (3, "999", "0.50", false),
        (3, "12", "0.550", false),
        (3, "12", "0.00", false),
        (3, "0e2", "0.010", false),
        (3, "100e-3", "99.9e-3", true),
        (3, "12e-4", "349e-6", false),
        (16, "123.456", "6.54321", true),
        (1, "1", "199999999999999999999999999999999999999e-39", true),
        (1, "1", "200000000000000000000000000000000000000e-39", true),
        (1, "1", "250000000000000000000000000000000000000e-39", true),
        (1, "1", "250000000000000000000000000000000000001e-39", true),
        (16, "1000000000000000", "100000000000000001e-4", true),
        (16, "1000000000000000", "999999999999999000e-3", true),
        (16, "9876543210987654", "1234567890123456789e-6", false),
        (3, "400", "959950e-2", false),
        (
            38,
            "1e37",
            "49999999999999999999999999999999999999e-39",
            true,
        ),
        (
            38,
            "1e37",
            "50000000000000000000000000000000000000e-39",
            true,
        ),
        (
            38,
            "1e37",
            "50000000000000000000000000000000000001e-39",
            true,
        ),
        (
            38,
            "1e37",
            "50000000000000000000000000000000000000e-40",
            true,
        ),
    ] {
        let a: Decimal = coarse.parse()?;
        let b: Decimal = fine.parse()?;
        let exp = b.exponent();
        // Use exact integer alignment followed by standalone rounding.
        let aligned = a.coefficient() * BigUint::from(10u8).pow((a.exponent() - exp) as u32);
        let coefficient = if subtract {
            aligned - b.coefficient()
        } else {
            aligned + b.coefficient()
        };
        let cx = Context::new(precision)?;
        for cx in [cx, cx.with_exponents(-2, 2)?.with_clamp(true)] {
            for mode in modes {
                for negative in [false, true] {
                    let a = a.clone().with_sign(negative);
                    let b = b.clone().with_sign(negative ^ subtract);
                    let exact = Decimal::from_parts(negative, coefficient.clone(), exp)?;
                    let mut cx = cx.with_rounding(mode);
                    cx.raise(Status::LOST_DIGITS);
                    let mut reference = cx;
                    let expected = reference.round(&exact);
                    for (x, y) in [(&a, &b), (&b, &a)] {
                        let mut add = cx;
                        let mut sub = cx;
                        let mut fma = cx;
                        let mut out = promoted.clone();
                        let sum = add.add(x, y);
                        let diff = sub.sub_into(&mut out, x, &-y);
                        let fused = fma.fma(x, &Decimal::ONE, y);
                        for (result, status) in [
                            (&sum, add.status()),
                            (diff, sub.status()),
                            (&fused, fma.status()),
                        ] {
                            let case = (precision, mode, x, y, cx.etiny());
                            assert!(
                                result.total_cmp(&expected).is_eq(),
                                "{case:?} {result} != {expected}"
                            );
                            assert_eq!(status, reference.status(), "{case:?}");
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn equal_scale_long_sums_match_exact_alignment() -> Test {
    let unit = BigUint::from(10u8).pow(120);
    let half = &unit / 2u8;
    let x = BigUint::from(1_234_567_890_123_456_789_012_345_678_901_234u128) * &unit;
    let y = BigUint::from(2_345_678_901_234_567_890_123_456_789_012_345u128) * &unit;
    let cases = [
        (&x + &unit / 3u8, y.clone()),
        (&x + &half - 1u8, y.clone()),
        (&x + &half, y.clone()),
        (&x + &half + 1u8, y),
        (&x + 1u8, &x - 1u8),
        (x.clone(), x.clone()),
        (x, BigUint::from(0u8)),
    ];
    for (a, b) in cases {
        for exp in [-190, -153, -145, -120, -2] {
            let a = Decimal::from_parts(false, a.clone(), exp)?;
            let b = Decimal::from_parts(false, b.clone(), exp)?;
            let ctx = Context::new(34)?;
            for ctx in [ctx, ctx.with_exponents(-8, 8)?.with_clamp(true)] {
                for mode in [
                    Rounding::HalfEven,
                    Rounding::HalfUp,
                    Rounding::HalfDown,
                    Rounding::HalfCeiling,
                    Rounding::HalfFloor,
                    Rounding::Down,
                    Rounding::Up,
                    Rounding::Floor,
                    Rounding::Ceiling,
                    Rounding::ZeroFiveUp,
                ] {
                    let mut ctx = ctx.with_rounding(mode);
                    ctx.raise(Status::LOST_DIGITS);
                    for neg in [false, true] {
                        let a = a.clone().with_sign(neg);
                        let b = b.clone().with_sign(neg);
                        for (lhs, rhs) in [(&a, &b), (&b, &a)] {
                            let mut exact = Context::UNLIMITED.with_rounding(mode);
                            let mut sum = ctx;
                            let mut diff = ctx;
                            let mut add_into = ctx;
                            let mut sub_into = ctx;
                            let mut sum_ref = ctx;
                            let mut diff_ref = ctx;
                            let mut sum_out = a.clone();
                            let mut diff_out = b.clone();
                            let want_sum = sum_ref.round(&exact.add(lhs, rhs));
                            let want_diff = diff_ref.round(&exact.sub(lhs, rhs));
                            let got_sum = sum.add(lhs, rhs);
                            let got_diff = diff.sub(lhs, rhs);
                            add_into.add_into(&mut sum_out, lhs, rhs);
                            sub_into.sub_into(&mut diff_out, lhs, rhs);
                            for (result, expected, status, expected_flags) in [
                                (&got_sum, &want_sum, sum.status(), sum_ref.status()),
                                (&sum_out, &want_sum, add_into.status(), sum_ref.status()),
                                (&got_diff, &want_diff, diff.status(), diff_ref.status()),
                                (&diff_out, &want_diff, sub_into.status(), diff_ref.status()),
                            ] {
                                assert!(
                                    result.total_cmp(expected).is_eq(),
                                    "{mode:?}, {exp}: {result} != {expected}"
                                );
                                assert_eq!(status, expected_flags, "{mode:?}, {exp}");
                            }
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn long_self_subtraction_keeps_the_clamped_zero_quantum() -> Test {
    let n = BigUint::from(10u8).pow(120);
    let ctx = Context::new(34)?.with_exponents(-8, 8)?.with_clamp(true);
    for (exp, expected_exp) in [(-200, -41), (-34, -34), (0, -25)] {
        let a = Decimal::from_parts(true, n.clone(), exp)?;
        for mode in [Rounding::HalfEven, Rounding::Floor] {
            let zero =
                Decimal::from_parts(mode == Rounding::Floor, BigUint::from(0u8), expected_exp)?;
            let expected_flags = Status::LOST_DIGITS
                | if exp == expected_exp {
                    Status::EMPTY
                } else {
                    Status::CLAMPED
                };
            let mut ctx = ctx.with_rounding(mode);
            ctx.raise(Status::LOST_DIGITS);
            assert!(ctx.sub(&a, &a).total_cmp(&zero).is_eq());
            assert_eq!(ctx.status(), expected_flags);
            ctx.clear_status();
            ctx.raise(Status::LOST_DIGITS);
            let mut out = a.clone();
            assert!(ctx.sub_into(&mut out, &a, &a).total_cmp(&zero).is_eq());
            assert_eq!(ctx.status(), expected_flags);
        }
    }
    Ok(())
}

#[test]
fn finish_coefficient_handles_extreme_exponents() -> Test {
    for (mode, overflow, underflow) in [
        (Rounding::HalfEven, [true, true], [false, false]),
        (Rounding::HalfUp, [true, true], [false, false]),
        (Rounding::HalfDown, [true, true], [false, false]),
        (Rounding::HalfCeiling, [true, true], [false, false]),
        (Rounding::HalfFloor, [true, true], [false, false]),
        (Rounding::Up, [true, true], [true, true]),
        (Rounding::Down, [false, false], [false, false]),
        (Rounding::Floor, [false, true], [false, true]),
        (Rounding::Ceiling, [true, false], [true, false]),
        (Rounding::ZeroFiveUp, [false, false], [true, true]),
    ] {
        let cx = Context::new(2)?
            .with_exponents(-2, 2)?
            .with_clamp(true)
            .with_rounding(mode);
        for (i, negative) in [false, true].into_iter().enumerate() {
            for sticky in [false, true] {
                let mut cx = cx;
                let n = DecimalUint::new(10);
                let x = cx.finish_coefficient(negative, n.clone(), i64::MAX, sticky);
                let max = if overflow[i] {
                    Decimal::INFINITY
                } else {
                    Decimal::new(99, -1)
                };
                assert!(x.total_cmp(&max.with_sign(negative)).is_eq(), "{mode:?}");
                assert_eq!(
                    cx.clear_status(),
                    Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
                );
                let y = cx.finish_coefficient(negative, n, i64::MIN, sticky);
                let min = Decimal::new(i128::from(underflow[i]), 3).with_sign(negative);
                assert!(y.total_cmp(&min).is_eq(), "{mode:?}");
                let mut status =
                    Status::UNDERFLOW | Status::SUBNORMAL | Status::ROUNDED | Status::INEXACT;
                if !underflow[i] {
                    status |= Status::CLAMPED;
                }
                assert_eq!(cx.status(), status);
            }
            for (exp, scale) in [(i64::MIN, 3), (i64::MAX, -1)] {
                let mut cx = cx;
                let x = cx.finish_coefficient(negative, DecimalUint::new(0), exp, false);
                assert!(
                    x.total_cmp(&Decimal::new(0, scale).with_sign(negative))
                        .is_eq()
                );
                assert_eq!(cx.status(), Status::CLAMPED);
            }
        }
    }
    Ok(())
}

#[test]
fn finish_coefficient_extreme_exponents_in_exact_context() {
    for negative in [false, true] {
        let mut cx = Context::UNLIMITED;
        let n = DecimalUint::new(10);
        let x = cx.finish_coefficient(negative, n.clone(), i64::MAX, false);
        assert!(x.total_cmp(&Decimal::INFINITY.with_sign(negative)).is_eq());
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::ROUNDED | Status::INEXACT
        );
        let x = cx.finish_coefficient(negative, n.clone(), i64::MAX, true);
        assert!(x.is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        for sticky in [false, true] {
            let y = cx.finish_coefficient(negative, n.clone(), i64::MIN, sticky);
            assert!(y.is_nan());
            assert_eq!(
                cx.clear_status(),
                Status::SUBNORMAL | Status::INSUFFICIENT_STORAGE
            );
        }
    }
}

#[test]
#[cfg(feature = "real")]
fn real_root_bounds_contain_exact_input_after_squaring() -> Test {
    use numkit::real::DecimalReal;
    for n in 1..=64 {
        let root = DecimalReal::from(n).sqrt();
        let x = Decimal::from(n);
        for places in [1, 4, 16] {
            let bounds = root.enclose(places)?;
            let (lo, hi) = bounds.as_bounds();
            assert!(*lo >= Decimal::ZERO && lo * lo <= x && x <= hi * hi);
            assert!(hi - lo <= Decimal::new(1, places as i32));
        }
    }
    Ok(())
}

#[test]
fn short_decimal_syntax() {
    // Every valid UTF-8 string through two bytes fits the default
    // context if it is a valid decimal literal.
    for word in 0..=u16::MAX {
        let bytes = word.to_be_bytes();
        let shortest = if word == 0 {
            0
        } else if word <= 255 {
            1
        } else {
            2
        };
        for n in shortest..=2 {
            let Ok(s) = core::str::from_utf8(&bytes[2 - n..]) else {
                continue;
            };
            let mut cx = Context::DEFAULT;
            let parsed = cx.parse(s);
            match s.parse::<Decimal>() {
                Ok(x) => {
                    assert!(parsed.total_cmp(&x).is_eq(), "{s:?}");
                    assert_eq!(cx.status(), Status::EMPTY, "{s:?}");
                }
                Err(_) => {
                    assert!(parsed.is_nan(), "{s:?}");
                    assert_eq!(
                        cx.status(),
                        Status::CONVERSION_SYNTAX | Status::INVALID_OPERATION,
                        "{s:?}"
                    );
                }
            }
        }
    }
}

#[test]
#[ignore = "requires PI_VECTOR from tools/pi_budget.py"]
fn pi_above_default_budget() -> Test {
    let reference = std::fs::read_to_string(std::env::var("PI_VECTOR")?)?;
    let mut cx = Context::new(99_969)?;
    let pi = cx.pi();
    assert_eq!(pi.precision(), 99_969);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    let actual = pi.to_string();
    assert_eq!(actual.len(), reference.trim_end().len());
    assert_eq!(
        actual
            .bytes()
            .zip(reference.bytes())
            .position(|(a, b)| a != b),
        None,
        "first differing byte"
    );
    Ok(())
}
