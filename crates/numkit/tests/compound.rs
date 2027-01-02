//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{Context, Decimal, Rational, Rounding, Status};

const MODES: [Rounding; 10] = [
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
];

type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("compound.txt").lines() {
        let mut fields = line.split_whitespace();
        let p = fields.next().unwrap().parse()?;
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let n = fields.next().unwrap().parse()?;
        let increment = fields.next().unwrap() == "1";
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields.next().unwrap().split_once(':').unwrap();
            let mask = bits.parse::<u16>()?;
            let mut expected = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    expected |= flag;
                }
            }
            let got = if increment {
                cx.compound_m1(&x, n)
            } else {
                cx.compound(&x, n)
            };
            let flags = cx.clear_status();
            assert_eq!(
                got.to_string(),
                number,
                "{x} {n} {increment} {mode:?} {flags:?}"
            );
            assert_eq!(flags, expected, "{x} {n} {increment} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 360);
    Ok(())
}

#[test]
fn exact_rational_powers() -> Test {
    for rate in ["-0.99995", "-0.125", "0.005", "0.1", "0.001234567", "2.3"] {
        let x: Decimal = rate.parse()?;
        let base = Rational::ONE + x.to_rational()?;
        for n in [-13, -2, -1, 1, 2, 6, 12] {
            let factor = base.checked_powi(n)?;
            let increment = &factor - &Rational::ONE;
            for mode in MODES {
                let mut cx = Context::new(8)?.with_rounding(mode);
                assert_eq!(cx.compound(&x, n), factor.to_decimal(&mut cx));
                assert_eq!(cx.compound_m1(&x, n), increment.to_decimal(&mut cx));
            }
        }
    }
    Ok(())
}

#[test]
fn ieee_domain_and_zero_signs() -> Test {
    let mut cx = Context::new(5)?;
    for x in [-Decimal::INFINITY, Decimal::new(-1001, 3)] {
        for n in [-1, 0, 1] {
            assert!(cx.compound(&x, n).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
            assert!(cx.compound_m1(&x, n).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
    }
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        for n in [-1, 0, 2] {
            assert_eq!(cx.compound(&x, n), Decimal::ONE);
            let q = cx.compound_m1(&x, n);
            assert!(q.is_zero());
            assert_eq!(
                q.is_sign_negative(),
                n != 0 && (x.is_sign_negative() ^ (n < 0))
            );
        }
    }
    for x in [-Decimal::ONE, Decimal::INFINITY, Decimal::NAN] {
        assert_eq!(cx.compound(&x, 0), Decimal::ONE);
        assert_eq!(cx.compound_m1(&x, 0), Decimal::ZERO);
    }
    assert_eq!(cx.compound(&-Decimal::ONE, 1), Decimal::ZERO);
    assert_eq!(cx.compound_m1(&-Decimal::ONE, 2), -Decimal::ONE);
    assert_eq!(cx.compound(&Decimal::INFINITY, -2), Decimal::ZERO);
    assert_eq!(cx.compound_m1(&Decimal::INFINITY, -1), -Decimal::ONE);
    assert_eq!(cx.compound(&Decimal::INFINITY, 3), Decimal::INFINITY);
    assert_eq!(cx.status(), Status::EMPTY);
    let nan: Decimal = "-sNaN23".parse()?;
    assert_eq!(cx.compound(&nan, 0).to_string(), "-NaN23");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    cx.traps = Status::DIVISION_BY_ZERO;
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.compound(&-Decimal::ONE, -1)),
            Err(Status::DIVISION_BY_ZERO)
        );
    }
    assert_eq!(cx.compound_m1(&-Decimal::ONE, i32::MIN), Decimal::INFINITY);
    assert_eq!(cx.status(), Status::DIVISION_BY_ZERO);
    Ok(())
}

#[test]
fn exact_and_wide_contexts() -> Test {
    let mut exact = Context::UNLIMITED;
    let x = Decimal::new(5, 3);
    assert_eq!(exact.compound_m1(&x, 6), "0.030377509393765625".parse()?);
    assert_eq!(exact.compound(&Decimal::ONE, -3), Decimal::new(125, 3));
    assert_eq!(exact.compound_m1(&Decimal::ONE, -3), Decimal::new(-875, 3));
    assert_eq!(exact.status(), Status::EMPTY);
    assert!(exact.compound(&Decimal::from(2), -1).is_nan());
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    // The allocator cannot hold 1 + x.
    let tiny: Decimal = "1e-999999999999999".parse()?;
    assert!(exact.compound(&tiny, 2).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut wide = Context::new(100_001)?;
    assert_eq!(wide.compound_m1(&x, 123), exact.compound_m1(&x, 123));
    assert_eq!(wide.status(), Status::EMPTY);
    // The unrounded power has 150,000 digits.
    let power = exact.compound(&x, 50_000);
    assert_eq!(wide.compound(&x, 50_000), wide.round(&power));
    Ok(())
}

#[test]
fn extreme_rates_and_periods() -> Test {
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    let tiny: Decimal = "1e-999999999999999999".parse()?;
    assert_eq!(
        cx.compound_m1(&tiny, -2),
        "-2.00e-999999999999999999".parse()?
    );
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    cx.rounding = Rounding::Ceiling;
    assert_eq!(
        cx.compound_m1(&tiny, -2),
        "-1.99e-999999999999999999".parse()?
    );
    assert_eq!(cx.compound(&tiny, i32::MAX), Decimal::new(101, 2));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    let huge: Decimal = "1e999999999999999999".parse()?;
    assert_eq!(cx.compound(&huge, i32::MAX), Decimal::INFINITY);
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    assert_eq!(cx.compound_m1(&huge, i32::MIN), Decimal::new(-999, 3));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.compound(&huge, i32::MIN).exponent(), cx.etiny());
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn padded_rate_with_exact_powers() -> Test {
    let rate: Decimal = format!("1.{}", "0".repeat(15_000)).parse()?;
    let mut cx = Context::new(8)?;
    // The coefficient of (1 + rate)^7 carries over 100,000 trailing zeros,
    // but 2^7, its reciprocal and their increments all fit exactly.
    for (periods, value, increment) in [
        (7, Decimal::from(128), Decimal::from(127)),
        (-7, Decimal::new(78125, 7), Decimal::new(-9921875, 7)),
    ] {
        assert_eq!(cx.compound(&rate, periods), value);
        assert!(!cx.clear_status().contains(Status::INEXACT));
        assert_eq!(cx.compound_m1(&rate, periods), increment);
        assert!(!cx.clear_status().contains(Status::INEXACT));
    }
    Ok(())
}
