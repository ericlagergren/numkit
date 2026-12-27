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
    let mut count = 0;
    for line in include_str!("certified_exp.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        assert_eq!(fields.next(), Some("exp"));
        let x: Decimal = fields.next().unwrap().parse()?;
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
            let got = cx.exp_certified(&x);
            let flags = cx.clear_status();
            assert_eq!(got.to_string(), number, "{x} {mode:?} {flags:?}");
            assert_eq!(flags, expected, "{x} {mode:?}");
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 410);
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
