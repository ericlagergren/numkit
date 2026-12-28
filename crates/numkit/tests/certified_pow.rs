//! Certified powers, independently bounded and exact decimal witnesses.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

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
    for line in include_str!("certified_pow.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let y: Decimal = fields.next().unwrap().parse()?;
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
            let got = cx.pow_certified_with_limit(&x, &y, 1024);
            assert_eq!(got.to_string(), number, "{x}^{y} {mode:?}");
            assert_eq!(cx.clear_status(), expected, "{x}^{y} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 570);
    Ok(())
}

#[test]
fn exact_integer_witnesses() -> Test {
    for base in [
        "-1.00", "0.100", "10.0", "-0.2", "0.2500", "2.000", "2E+3", "1250.0", "-3.75", "1.001",
    ] {
        let x: Decimal = base.parse()?;
        let mut exact = Context::UNLIMITED;
        let mut product = Decimal::ONE;
        for n in 1..=18 {
            product = exact.mul(&product, &x);
            assert_eq!(exact.status(), Status::EMPTY);
            for p in [1, 3, 12] {
                for mode in MODES {
                    let mut cx = Context::new(p)?
                        .with_exponents(-9, 9)?
                        .with_clamp(true)
                        .with_rounding(mode);
                    for power in [n, -n] {
                        let y = Decimal::new(100 * power, 2);
                        let expected = if power < 0 {
                            cx.div(&Decimal::ONE, &product)
                        } else {
                            cx.round(&product)
                        };
                        let flags = cx.clear_status();
                        let actual = cx.pow_certified_with_limit(&x, &y, 128);
                        assert!(
                            actual.total_cmp(&expected).is_eq(),
                            "{x}^{y} {mode:?} p={p}: {actual} vs {expected}"
                        );
                        assert_eq!(cx.clear_status(), flags, "{x}^{y} {mode:?} p={p}");
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn decimal_fractional_exponents() -> Test {
    // Each exact value below includes enough trailing zeros to force
    // full-width rounding. Fractional powers always signal inexactness.
    for (a, b, reference) in [
        ("4.000", "1.50", "8.000000000000"),
        ("4", "-1.5000", "0.125000000000"),
        ("0.25", "1.5", "0.125000000000"),
        ("2.25", "1.5", "3.375000000000"),
        ("1.4641", "0.75", "1.331000000000"),
        ("0.00032", "-1.2", "15625.000000000000"),
        ("32", "0.200", "2.000000000000"),
        ("1.00", "0.001", "1.000000000000"),
        ("1", "Infinity", "1.000000000000"),
        ("1E-8192", "0.0001220703125", "0.100000000000"),
        ("1E+8192", "-0.0001220703125", "0.100000000000"),
        ("1E-8", "0.5", "0.000100000000000"),
        ("0.0000990025", "0.5", "0.009950000000000"),
        ("0.0000000025", "0.5", "0.000050000000000"),
        ("9E+8", "0.5", "30000.000000000000"),
    ] {
        let x: Decimal = a.parse()?;
        let y: Decimal = b.parse()?;
        let value: Decimal = reference.parse()?;
        for p in [1, 2, 3, 7] {
            for mode in MODES {
                let mut cx = Context::new(p)?
                    .with_exponents(-2, 4)?
                    .with_clamp(true)
                    .with_rounding(mode);
                let want = cx.round(&value);
                let mut flags = cx.clear_status() | Status::ROUNDED | Status::INEXACT;
                if flags.contains(Status::SUBNORMAL) {
                    flags |= Status::UNDERFLOW;
                }
                let actual = cx.pow_certified_with_limit(&x, &y, 1024);
                assert!(
                    actual.total_cmp(&want).is_eq(),
                    "{x}^{y} {mode:?} p={p}: {actual} vs {want}"
                );
                assert_eq!(cx.clear_status(), flags, "{x}^{y} {mode:?} p={p}");
            }
        }
    }
    Ok(())
}

#[test]
fn specials_and_signed_zero() -> Test {
    let invalid = Status::INVALID_OPERATION;
    let odd = "-100000000000000000000000000001";
    let even = "-100000000000000000000000000002";
    for (a, b, z, flags) in [
        ("-0e-99", odd, "-Infinity", Status::EMPTY),
        ("-0.00", even, "Infinity", Status::EMPTY),
        ("-0.000", "3", "-0", Status::EMPTY),
        ("-0", "-0.5", "Infinity", Status::EMPTY),
        ("-0", "0.5", "0", Status::EMPTY),
        ("-0", "0", "NaN", invalid),
        ("0", "-0", "NaN", invalid),
        ("-Infinity", odd, "-0", Status::EMPTY),
        ("-Infinity", even, "0", Status::EMPTY),
        ("-Infinity", "3", "-Infinity", Status::EMPTY),
        ("-Infinity", "0.5", "NaN", invalid),
        ("Infinity", "-Infinity", "0", Status::EMPTY),
        ("-1", "Infinity", "NaN", invalid),
        ("-32", "0.2", "NaN", invalid),
        ("-2", "0.5", "NaN", invalid),
        ("-2", "-0", "1", Status::EMPTY),
        ("-2", "sNaN7", "NaN7", invalid),
        ("NaN3", "-sNaN4", "-NaN4", invalid),
        ("-NaN7", "0", "-NaN7", Status::EMPTY),
        ("0.999", "Infinity", "0", Status::EMPTY),
        ("1.01", "-Infinity", "0", Status::EMPTY),
        ("1.01", "Infinity", "Infinity", Status::EMPTY),
    ] {
        let mut cx = Context::DEFAULT;
        let got = cx.pow_certified_with_limit(&a.parse()?, &b.parse()?, 0);
        assert_eq!(got.to_string(), z, "{a}^{b}");
        assert_eq!(cx.status(), flags, "{a}^{b}");
    }
    Ok(())
}

#[test]
fn integer_decision_threshold() -> Test {
    let mut cx = Context::new(12)?;
    let two = Decimal::from(2);
    // The caller's limit intervenes before the 4p proof. Here the
    // exact result has only seven digits and must never be inexact.
    assert!(
        cx.pow_certified_with_limit(&two, &Decimal::from(20), 19)
            .is_nan()
    );
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        cx.pow_certified_with_limit(&two, &Decimal::from(20), 20),
        Decimal::from(1 << 20)
    );
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for mode in MODES {
        cx.rounding = mode;
        for n in [47, 48, 49] {
            let product = Decimal::from(1i128 << n);
            for power in [n, -n] {
                let y = Decimal::from(power);
                let want = if power > 0 {
                    cx.round(&product)
                } else {
                    cx.div(&Decimal::ONE, &product)
                };
                let flags = cx.clear_status();
                let got = cx.pow_certified_with_limit(&two, &y, 32);
                if n < 48 {
                    assert!(got.is_nan());
                    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
                } else {
                    assert!(got.total_cmp(&want).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                }
                let got = cx.pow_certified_with_limit(&two, &y, 64);
                assert!(got.total_cmp(&want).is_eq());
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn exact_context_and_padding() -> Test {
    let mut exact = Context::UNLIMITED;
    let x: Decimal = "2.000".parse()?;
    let y = Decimal::from(4);
    assert_eq!(
        exact.pow_certified_with_limit(&x, &y, 16).to_string(),
        "16.000000000000"
    );
    assert_eq!(exact.pow_certified(&x, &-y), Decimal::new(625, 4));
    assert_eq!(exact.clear_status(), Status::EMPTY);
    assert!(
        exact
            .pow_certified_with_limit(&x, &Decimal::from(4), 13)
            .is_nan()
    );
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    for (a, b) in [("3", "-2"), ("32", "0.2")] {
        assert!(exact.pow_certified(&a.parse()?, &b.parse()?).is_nan());
        assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    }
    let padded = format!("2.{}", "0".repeat(10_000)).parse()?;
    let mut cx = Context::new(6)?;
    assert_eq!(
        cx.pow_certified_with_limit(&padded, &Decimal::from(3), 6)
            .to_string(),
        "8.00000"
    );
    assert_eq!(cx.clear_status(), Status::ROUNDED);
    assert_eq!(
        cx.pow_certified_with_limit(&padded, &Decimal::from(-3), 6)
            .to_string(),
        "0.125"
    );
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn exact_power_below_etiny() -> Test {
    let mut cx = Context::UNLIMITED.with_traps(Status::SUBNORMAL);
    for (x, n) in [("1e-999999999999999999", 2), ("1e999999999999999999", -2)] {
        cx.raise(Status::OVERFLOW);
        let z = cx.pow_certified(&x.parse()?, &Decimal::from(n));
        assert!(z.is_nan());
        assert_eq!(cx.check(), Ok(()));
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
    }
    Ok(())
}

#[test]
fn perfect_roots_and_guard_budget() -> Test {
    let mut cx = Context::new(65)?;
    let x = Decimal::from(1024);
    let y = Decimal::new(1, 1);
    for neg in [false, true] {
        let a = cx.pow_certified_with_limit(&x, &y.clone().with_sign(neg), 65);
        assert_eq!(
            a,
            if neg {
                Decimal::new(5, 1)
            } else {
                Decimal::from(2)
            }
        );
        assert_eq!(a.precision(), 65);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let mut narrow = Context::new(2)?
        .with_exponents(-2, 1)?
        .with_rounding(Rounding::Up);
    let z = narrow.pow_certified(&Decimal::from(81), &Decimal::new(75, 2));
    assert_eq!(z, Decimal::from(27));
    assert_eq!(narrow.status(), Status::INEXACT | Status::ROUNDED);

    // The unrounded positive power exceeds even the global exponent
    // limit. A failed exact probe must not leak its overflow status or
    // give a zero reciprocal. The final answer is subnormal and nonzero.
    let x = "4e666666666666666668".parse()?;
    let y = Decimal::new(-15, 1);
    let mut cx = Context::DEFAULT;
    assert!(cx.pow_certified_with_limit(&x, &y, 16).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(
        cx.pow_certified_with_limit(&x, &y, 100),
        "1.25e-1000000000000000003".parse()?
    );
    assert_eq!(
        cx.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW
    );
    Ok(())
}

#[test]
fn tiny_and_extreme_exponents() -> Test {
    let mut cx = Context::new(1)?.with_exponents(0, 0)?;
    let eps: Decimal = "1e-999999999999999999".parse()?;
    let huge: Decimal = "1e999999999999999999".parse()?;
    let odd: Decimal = "10000000000000000000000000000000000001".parse()?;
    for mode in MODES {
        cx.rounding = mode;
        for (exponent, proxy) in [
            (&eps, "0.99999"),
            (&-&eps, "1.00001"),
            (&huge, "1e-10"),
            (&-&huge, "1e10"),
        ] {
            let want = cx.round(&proxy.parse()?);
            let flags = cx.clear_status();
            let got = cx.pow_certified(&Decimal::new(5, 1), exponent);
            assert!(got.total_cmp(&want).is_eq(), "{exponent} {mode:?}");
            assert_eq!(cx.clear_status(), flags);
        }
        let want = cx.round(&Decimal::new(-1, -10));
        let flags = cx.clear_status();
        assert!(
            cx.pow_certified(&Decimal::from(-2), &odd)
                .total_cmp(&want)
                .is_eq()
        );
        assert_eq!(cx.clear_status(), flags);
    }
    let mut cx = Context::new(6)?;
    let x = "-1.00".parse()?;
    assert_eq!(cx.pow_certified(&x, &odd).to_string(), "-1.00000");
    assert_eq!(cx.clear_status(), Status::ROUNDED);
    assert_eq!(cx.pow_certified(&x, &-odd).to_string(), "-1");
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn cancellation_and_retry() -> Test {
    let mut cx = Context::new(16)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
    let xs = [
        format!("1.{}1", "0".repeat(499)),
        format!("0.{}", "9".repeat(500)),
    ];
    for (i, argument) in xs.into_iter().enumerate() {
        let x = argument.parse()?;
        let y = Decimal::new(1, -500).with_sign(i == 1);
        cx.raise(Status::UNDERFLOW);
        assert_eq!(
            cx.checked(|c| c.pow_certified_with_limit(&x, &y, 256)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
        assert_eq!(
            cx.clear_status(),
            Status::UNDERFLOW | Status::INSUFFICIENT_STORAGE
        );
        // (1 ± ε)^(±1/ε) differs from e by less than 10^-498.
        assert_eq!(
            cx.pow_certified_with_limit(&x, &y, 1024),
            "2.718281828459045".parse()?
        );
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}
