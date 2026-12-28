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
            let y = match op {
                "log" => cx.ln_certified(&x),
                "log10" => cx.log10_certified(&x),
                "log1p" => cx.ln_1p_certified(&x),
                _ => return Err("unknown logarithm in MPFR fixture".into()),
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
    assert_eq!(checked, 2580);
    Ok(())
}

#[test]
fn shifted_domain_and_zero() -> Result {
    let mut cx = Context::new(4)?;
    for s in ["-0.00", "0.000", "-NaN7", "Infinity"] {
        assert_eq!(cx.ln_1p_certified_with_limit(&s.parse()?, 0).to_string(), s);
        assert_eq!(cx.clear_status(), Status::EMPTY);
    }
    for (s, result, status) in [
        ("-1.0", "-Infinity", Status::DIVISION_BY_ZERO),
        ("-1.0000000001", "NaN", Status::INVALID_OPERATION),
        ("-Infinity", "NaN", Status::INVALID_OPERATION),
        ("-sNaN7", "-NaN7", Status::INVALID_OPERATION),
    ] {
        let z = cx.ln_1p_certified_with_limit(&s.parse()?, 0);
        assert_eq!(z.to_string(), result);
        assert_eq!(cx.clear_status(), status);
    }
    let mut clamped = cx.with_exponents(-1, 1)?.with_clamp(true);
    assert_eq!(
        clamped.ln_1p_certified(&-Decimal::ZERO).to_string(),
        "-0.00"
    );
    assert_eq!(clamped.clear_status(), Status::CLAMPED);
    for mut c in [Context::UNLIMITED, Context::new(100_001)?] {
        assert!(c.ln_1p_certified(&Decimal::ONE).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for s in ["1e-500", "1", "1e500"] {
        assert!(cx.ln_1p_certified_with_limit(&s.parse()?, 3).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn shifted_argument_near_minus_one() -> Result {
    let x = format!("-0.{}", "9".repeat(90)).parse()?;
    let traps = Status::DIVISION_BY_ZERO | Status::INSUFFICIENT_STORAGE | Status::INEXACT;
    let mut cx = Context::new(6)?.with_traps(traps);
    cx.raise(Status::OVERFLOW);
    // Until w reaches 90, rounding x down gives −1. The lower bound
    // touching zero is inconclusive and does not signal a pole.
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.ln_1p_certified_with_limit(&x, 60)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    // ln(1 + x) is −90 ln(10).
    let z = cx.ln_1p_certified_with_limit(&x, 128);
    assert_eq!(z.to_string(), "-207.233");
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.traps, traps);
    assert_eq!(
        cx.checked(|c| c.ln_1p_certified(&-Decimal::ONE)),
        Err(Status::DIVISION_BY_ZERO)
    );
    Ok(())
}

#[test]
fn shifted_tiny_corrections() -> Result {
    let mut cx = Context::new(50)?;
    let x = Decimal::new(5, 50);
    assert!(cx.ln_1p_certified_with_limit(&x, 50).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let inexact = Status::ROUNDED | Status::INEXACT;
    // The quadratic correction subtracts 1.25 ulps.
    for (mode, digit) in [(Rounding::HalfEven, 9), (Rounding::Floor, 8)] {
        cx.rounding = mode;
        let expected = format!("4.{}{}E-50", "9".repeat(48), digit);
        assert_eq!(cx.ln_1p_certified_with_limit(&x, 250).to_string(), expected);
        assert_eq!(cx.clear_status(), inexact);
    }
    // Just below the smallest normal on the positive side only.
    let mut cx = Context::new(3)?.with_exponents(-20, 20)?;
    let tiny = Decimal::new(1, 20);
    assert_eq!(cx.ln_1p_certified_with_limit(&tiny, 3), tiny);
    assert_eq!(
        cx.clear_status(),
        inexact | Status::SUBNORMAL | Status::UNDERFLOW
    );
    assert_eq!(cx.ln_1p_certified_with_limit(&-tiny.clone(), 3), -tiny);
    assert_eq!(cx.clear_status(), inexact);
    Ok(())
}

#[test]
fn shifted_huge_exponent_gaps() -> Result {
    let mut cx = Context::new(4)?.with_rounding(Rounding::Floor);
    for (x, z) in [
        ("1e-999999999999999990", "9.999E-999999999999999991"),
        ("-1e-999999999999999990", "-1.001E-999999999999999990"),
    ] {
        let got = cx.ln_1p_certified_with_limit(&x.parse()?, 4);
        assert_eq!(got.to_string(), z);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    // Rounding 1 + x upward at 16 digits could overflow. Its logarithm
    // fits and has the same adjacent values as 10^18 ln(10).
    let x = "9.9999999999999999999999999999999999999999999e999999999999999999".parse()?;
    for (mode, expected) in [
        (Rounding::Floor, "2.302585092994045E+18"),
        (Rounding::Ceiling, "2.302585092994046E+18"),
    ] {
        let mut cx = Context::new(16)?.with_rounding(mode);
        assert_eq!(cx.ln_1p_certified(&x).to_string(), expected);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}
