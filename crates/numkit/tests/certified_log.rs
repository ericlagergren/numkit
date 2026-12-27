//! Certified logarithms and independent directed MPFR references.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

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

#[test]
fn domains_and_exact_inputs() -> Result {
    let mut cx = Context::new(6)?.with_traps(Status::INVALID_OPERATION);
    for op in [
        Context::ln_certified_with_limit,
        Context::log10_certified_with_limit,
    ] {
        for (x, y) in [
            ("-0.00", "-Infinity"),
            ("0", "-Infinity"),
            ("Infinity", "Infinity"),
            ("1.000", "0"),
            ("-NaN1234", "-NaN1234"),
        ] {
            assert_eq!(op(&mut cx, &x.parse()?, 0).to_string(), y);
            assert_eq!(cx.status(), Status::EMPTY);
        }
        let mut clamped = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
        assert_eq!(op(&mut clamped, &Decimal::ONE, 0).to_string(), "0.00");
        assert_eq!(clamped.status(), Status::CLAMPED);
        for (x, y) in [("-1", "NaN"), ("-Infinity", "NaN"), ("sNaN42", "NaN42")] {
            assert_eq!(op(&mut cx, &x.parse()?, 0).to_string(), y);
            assert_eq!(cx.check(), Err(Status::INVALID_OPERATION));
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
    }
    assert_eq!(
        cx.log10_certified_with_limit(&"1000.00".parse()?, 0),
        Decimal::from(3)
    );
    assert_eq!(
        cx.log10_certified_with_limit(&"1e-123".parse()?, 0),
        Decimal::from(-123)
    );
    assert_eq!(cx.status(), Status::EMPTY);
    for mode in MODES {
        let mut cx = Context::new(1)?.with_rounding(mode);
        let mut reference = cx;
        for power in [15, -15, 20] {
            let x = Decimal::new(1, -power);
            assert_eq!(
                cx.log10_certified_with_limit(&x, 0),
                reference.round(&Decimal::from(power))
            );
            assert_eq!(cx.clear_status(), reference.clear_status());
        }
    }
    Ok(())
}

#[test]
fn exhaustion_and_traps() -> Result {
    let mut cx = Context::new(8)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
    for op in [
        Context::ln_certified_with_limit,
        Context::log10_certified_with_limit,
    ] {
        let x: Decimal = "1.000000000000000000000000000001".parse()?;
        cx.raise(Status::CLAMPED);
        assert!(op(&mut cx, &x, 16).is_nan());
        assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(
            cx.clear_status(),
            Status::CLAMPED | Status::INSUFFICIENT_STORAGE
        );
        assert!(op(&mut cx, &x, 128).is_finite());
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        let mut exact = Context::UNLIMITED;
        assert!(op(&mut exact, &Decimal::from(2), usize::MAX).is_nan());
        assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn boundary_cases() -> Result {
    for (base10, x, want) in [
        (false, "2", "0.6931471805599453094172321214581766"),
        (false, "10", "2.302585092994045684017991454684364"),
        (true, "2", "0.3010299956639811952137388947244930"),
        (true, "0.5", "-0.3010299956639811952137388947244930"),
    ] {
        let mut cx = Context::DECIMAL128;
        let x = x.parse()?;
        let y = if base10 {
            cx.log10_certified(&x)
        } else {
            cx.ln_certified(&x)
        };
        assert_eq!(y.to_string(), want);
        assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    }
    let mut cx = Context::new(5)?.with_exponents(-1, 2)?;
    let tiny: Decimal = "0.99999991000000405".parse()?;
    let y = cx.ln_certified(&tiny);
    assert!(y.is_zero() && y.is_sign_negative());
    assert_eq!(
        cx.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::UNDERFLOW | Status::SUBNORMAL | Status::CLAMPED
    );
    let huge: Decimal = "2.7e6144".parse()?;
    assert_eq!(cx.log10_certified(&huge), Decimal::INFINITY);
    assert_eq!(
        cx.status(),
        Status::INEXACT | Status::ROUNDED | Status::OVERFLOW
    );
    Ok(())
}

#[test]
fn mpfr() -> Result {
    let data = include_str!("certified_log.txt");
    let mut checked = 0;
    for row in data.lines() {
        let mut fields = row.split_whitespace();
        let p = fields.next().unwrap().parse::<usize>()?;
        let op = fields.next().unwrap();
        let x = fields.next().unwrap().parse::<Decimal>()?;
        let max = match p {
            5 => 2,
            7 => 96,
            16 => 384,
            _ => 6144,
        };
        for mode in MODES {
            let mut cx = Context::new(p)?
                .with_exponents(1 - max, max)?
                .with_clamp(true)
                .with_rounding(mode);
            let (expected, mask) = fields.next().unwrap().split_once(':').unwrap();
            let mask = mask.parse::<u16>()?;
            let expected = expected.parse::<Decimal>()?;
            let mut flags = Status::EMPTY;
            for (bit, flag) in [
                (0, Status::CLAMPED),
                (5, Status::INEXACT),
                (7, Status::OVERFLOW),
                (8, Status::ROUNDED),
                (9, Status::SUBNORMAL),
                (10, Status::UNDERFLOW),
            ] {
                if mask & (1 << bit) != 0 {
                    flags |= flag;
                }
            }
            let y = if op == "log" {
                cx.ln_certified(&x)
            } else {
                cx.log10_certified(&x)
            };
            assert!(
                y.total_cmp(&expected).is_eq(),
                "{op}({x}) p={p} {mode:?}, got {y}, expected {expected}"
            );
            assert_eq!(cx.status(), flags, "{op}({x}) p={p} {mode:?}");
            checked += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(checked, 2100);
    Ok(())
}
