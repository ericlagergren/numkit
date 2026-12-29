//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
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
    check_vectors(
        include_str!("certified_exp.txt"),
        "exp",
        Context::exp_certified,
        1060,
    )
}

#[test]
fn shifted_directed_mpfr() -> Test {
    check_vectors(
        include_str!("certified_expm1.txt"),
        "expm1",
        Context::exp_m1_certified,
        730,
    )
}

fn check_vectors(
    input: &str,
    name: &str,
    f: fn(&mut Context, &Decimal) -> Decimal,
    total: usize,
) -> Test {
    let mut count = 0;
    for line in input.lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().ok_or("missing emin")?.parse()?;
        let emax = fields.next().ok_or("missing emax")?.parse()?;
        let clamp = if name == "exp" {
            match fields.next() {
                Some("0") => false,
                Some("1") => true,
                _ => return Err("invalid clamp".into()),
            }
        } else {
            true
        };
        let p = fields.next().ok_or("missing precision")?.parse()?;
        assert_eq!(fields.next(), Some(name));
        let x: Decimal = fields.next().ok_or("missing argument")?.parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(clamp);
        for mode in MODES {
            cx.rounding = mode;
            let (number, bits) = fields
                .next()
                .and_then(|pair| pair.split_once(':'))
                .ok_or("missing result or flags")?;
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
            let got = f(&mut cx, &x);
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{x} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, total);
    Ok(())
}

#[test]
fn refine_or_signal_exhaustion() -> Test {
    let mut cx = Context::new(3)?;
    // Just below ln(1.245), a half-even rounding boundary for exp.
    let x: Decimal = "0.2191355299166709374175024293869911743991005028681846157353019851475344417831998966341852".parse()?;
    cx.traps = Status::INSUFFICIENT_STORAGE | Status::INEXACT;
    cx.raise(Status::OVERFLOW);
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.exp_certified_with_limit(&x, 30)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(cx.exp_certified_with_limit(&x, 140), Decimal::new(124, 2));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    assert!(cx.exp_certified_with_limit(&x, 2).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut exact = Context::UNLIMITED;
    assert!(exact.exp_certified(&Decimal::ONE).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn exact_and_special_inputs() -> Test {
    let mut cx = Context::DEFAULT;
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        assert_eq!(cx.exp_certified_with_limit(&x, 0), Decimal::ONE);
    }
    assert_eq!(cx.exp_certified(&Decimal::INFINITY), Decimal::INFINITY);
    let z = cx.exp_certified(&-Decimal::INFINITY);
    assert!(z.is_zero() && !z.is_sign_negative());
    assert_eq!(cx.exp_certified(&"-NaN7".parse()?).to_string(), "-NaN7");
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(cx.exp_certified(&"sNaN8".parse()?).to_string(), "NaN8");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let mut clamped = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for x in [Decimal::ZERO, -Decimal::INFINITY] {
        let z = clamped.exp_certified_with_limit(&x, 0);
        assert_eq!(z.exponent(), -2);
        assert_eq!(clamped.clear_status(), Status::CLAMPED);
    }
    Ok(())
}

#[test]
fn enormous_exponents() -> Test {
    let mut cx = Context::DEFAULT;
    for (n, adjusted) in [(1, 434294481903251827), (-1, -434294481903251828)] {
        let z = cx.exp_certified(&Decimal::new(n, -18));
        assert_eq!(z.adjusted(), adjusted);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    for x in ["3e18", "1e19", "1e999999999999999999"] {
        let x: Decimal = x.parse()?;
        assert_eq!(cx.exp_certified(&x), Decimal::INFINITY);
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INEXACT | Status::ROUNDED
        );
        assert_eq!(cx.exp_certified(&-x), Decimal::ZERO);
        assert_eq!(
            cx.clear_status(),
            Status::UNDERFLOW
                | Status::SUBNORMAL
                | Status::CLAMPED
                | Status::INEXACT
                | Status::ROUNDED
        );
    }
    let tiny = "1e-999999999999999999".parse()?;
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.exp_certified(&tiny).to_string(), "1.000000000000001");
    cx.rounding = Rounding::Floor;
    assert_eq!(cx.exp_certified(&-tiny).to_string(), "0.9999999999999999");
    Ok(())
}

#[test]
fn shifted_specials_and_budgets() -> Test {
    let mut cx = Context::new(4)?;
    for x in ["0.00", "-0.000", "0E+2", "-NaN7", "Infinity"] {
        let z = cx.exp_m1_certified_with_limit(&x.parse()?, 0);
        assert_eq!(z.to_string(), x);
        assert_eq!(cx.clear_status(), Status::EMPTY);
    }
    let z = cx.exp_m1_certified_with_limit(&"sNaN8".parse()?, 0);
    assert_eq!(z.to_string(), "NaN8");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let mut clamped = cx.with_exponents(-1, 1)?.with_clamp(true);
    for (s, out) in [
        ("-Infinity", "-1.00"),
        ("-0", "-0.00"),
        ("0.00000", "0.0000"),
    ] {
        let z = clamped.exp_m1_certified_with_limit(&s.parse()?, 0);
        assert_eq!(z.to_string(), out);
        assert_eq!(clamped.clear_status(), Status::CLAMPED);
    }
    for mut c in [Context::UNLIMITED, Context::new(100_001)?] {
        assert_eq!(c.exp_m1_certified(&-Decimal::INFINITY), -Decimal::ONE);
        assert!(c.exp_m1_certified(&Decimal::ONE).is_nan());
        assert_eq!(c.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for s in ["1", "1e-500", "-1e500", "1e500"] {
        assert!(cx.exp_m1_certified_with_limit(&s.parse()?, 3).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn shifted_refinement_and_traps() -> Test {
    let mut cx = Context::new(3)?.with_traps(Status::INSUFFICIENT_STORAGE | Status::INEXACT);
    // The lower decimal neighbor of ln(2.245) in the MPFR fixture.
    let x = "0.808705521194217615800306759999205018140870882921362533359981511629397733796245978399229813".parse()?;
    cx.raise(Status::OVERFLOW);
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.exp_m1_certified_with_limit(&x, 40)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(
        cx.exp_m1_certified_with_limit(&x, 140),
        Decimal::new(124, 2)
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn shifted_cancellation_and_tiny_boundary() -> Test {
    // At p=50 the quadratic correction is 1.25 ulps. A proxy for a
    // vanishingly small correction would round to the wrong neighbor.
    let mut cx = Context::new(50)?;
    let x = Decimal::new(5, 50);
    assert!(cx.exp_m1_certified_with_limit(&x, 50).is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    for (mode, digit) in [(Rounding::HalfEven, 1), (Rounding::Ceiling, 2)] {
        cx.rounding = mode;
        let expected = format!("5.{}{}E-50", "0".repeat(48), digit);
        assert_eq!(
            cx.exp_m1_certified_with_limit(&x, 250).to_string(),
            expected
        );
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    // Exactly at a power of ten, expm1(−x) is smaller in magnitude.
    // Its pre-rounding tininess must survive rounding back to −x.
    let mut cx = Context::new(3)?.with_exponents(-20, 20)?;
    let tiny = Decimal::new(1, 20);
    let inexact = Status::ROUNDED | Status::INEXACT;
    assert_eq!(cx.exp_m1_certified_with_limit(&tiny, 3), tiny);
    assert_eq!(cx.clear_status(), inexact);
    assert_eq!(cx.exp_m1_certified_with_limit(&-tiny.clone(), 3), -tiny);
    assert_eq!(
        cx.clear_status(),
        inexact | Status::SUBNORMAL | Status::UNDERFLOW
    );
    Ok(())
}

#[test]
fn shifted_large_exponent_gaps() -> Test {
    let mut cx = Context::new(4)?.with_rounding(Rounding::Ceiling);
    let inexact = Status::ROUNDED | Status::INEXACT;
    for (x, z) in [
        ("1e-999999999999999990", "1.001E-999999999999999990"),
        ("-1e-999999999999999990", "-9.999E-999999999999999991"),
        ("-15", "-0.9999"),
        ("-1e999999999999999999", "-0.9999"),
    ] {
        let got = cx.exp_m1_certified_with_limit(&x.parse()?, 4);
        assert_eq!(got.to_string(), z);
        assert_eq!(cx.clear_status(), inexact);
    }
    let y = cx.exp_m1_certified(&Decimal::new(1, -18));
    assert_eq!(y.adjusted(), 434294481903251827);
    assert_eq!(cx.clear_status(), inexact);
    for x in ["3e18", "1e19", "1e999999999999999999"] {
        assert_eq!(cx.exp_m1_certified(&x.parse()?), Decimal::INFINITY);
        assert_eq!(cx.clear_status(), inexact | Status::OVERFLOW);
    }
    Ok(())
}
