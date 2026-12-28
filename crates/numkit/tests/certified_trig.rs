//! Independent MPFR enclosures and decimal projection conditions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

#[path = "certified_trig/sinc.rs"]
mod sinc;
#[path = "certified_trig/tangent.rs"]
mod tangent;
#[path = "certified_trig/turn.rs"]
mod turn;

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

fn reference(field: &str) -> Result<(&str, Status), Box<dyn std::error::Error>> {
    let (value, bits) = field.split_once(':').ok_or("missing status")?;
    let mask = bits.parse::<u16>()?;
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
    Ok((value, flags))
}

#[test]
fn directed_mpfr() -> Test {
    let mut count = 0;
    for line in include_str!("certified_trig.txt").lines() {
        let mut fields = line.split_whitespace();
        let emin = fields.next().unwrap().parse()?;
        let emax = fields.next().unwrap().parse()?;
        let p = fields.next().unwrap().parse()?;
        let x: Decimal = fields.next().unwrap().parse()?;
        let mut cx = Context::new(p)?
            .with_exponents(emin, emax)?
            .with_clamp(true);
        for mode in MODES {
            cx.rounding = mode;
            let (s, sf) = reference(fields.next().unwrap())?;
            let (c, cf) = reference(fields.next().unwrap())?;
            let (a, b) = cx.sin_cos_certified(&x);
            assert_eq!(a.to_string(), s, "sin({x}) {mode:?}");
            assert_eq!(b.to_string(), c, "cos({x}) {mode:?}");
            assert_eq!(cx.clear_status(), sf | cf, "pair({x}) {mode:?}");
            assert!(a.total_cmp(&cx.sin_certified(&x)).is_eq());
            assert_eq!(cx.clear_status(), sf, "sin({x}) {mode:?}");
            assert!(b.total_cmp(&cx.cos_certified(&x)).is_eq());
            assert_eq!(cx.clear_status(), cf, "cos({x}) {mode:?}");
            count += 2;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 2440);
    Ok(())
}

#[test]
fn exact_and_special() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for (value, exponent, flags) in [
        ("-0.000", -3, Status::EMPTY),
        ("-0e-1234", -4, Status::CLAMPED),
        ("0e1234", -2, Status::CLAMPED),
    ] {
        let x: Decimal = value.parse()?;
        let s = cx.sin_certified_with_limit(&x, 0);
        assert!(s.is_zero());
        assert_eq!(s.is_sign_negative(), x.is_sign_negative());
        assert_eq!(s.exponent(), exponent);
        assert_eq!(cx.clear_status(), flags);
        let c = cx.cos_certified_with_limit(&x, 0);
        assert_eq!(c, Decimal::ONE);
        assert_eq!(c.exponent(), -2);
        assert_eq!(cx.clear_status(), Status::CLAMPED);
        let (a, b) = cx.sin_cos_certified_with_limit(&x, 0);
        assert!(a.total_cmp(&s).is_eq());
        assert!(b.total_cmp(&c).is_eq());
        assert_eq!(cx.clear_status(), flags | Status::CLAMPED);
    }
    for (input, want, flags) in [
        ("-NaN7", "-NaN7", Status::EMPTY),
        ("sNaN8", "NaN8", Status::INVALID_OPERATION),
        ("Infinity", "NaN", Status::INVALID_OPERATION),
        ("-Infinity", "NaN", Status::INVALID_OPERATION),
    ] {
        let (s, c) = cx.sin_cos_certified_with_limit(&input.parse()?, 0);
        assert_eq!(s.to_string(), want);
        assert_eq!(c.to_string(), want);
        assert_eq!(cx.clear_status(), flags);
    }
    Ok(())
}

#[test]
fn separate_and_joint_decisions() -> Test {
    // The nearest sinusoid extremum rounds readily to ±1. The distance
    // from the other component's zero is unresolved at 32 places.
    let half = "1.570796326794896619231321691639751442098584699687552910487472296153";
    let pi = "3.141592653589793238462643383279502884197169399375105820974944592307";
    let mut cx = Context::new(6)?.with_traps(Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    type Operation = fn(&mut Context, &Decimal, usize) -> Decimal;
    for (arg, want, easy, hard) in [
        (
            half,
            Decimal::ONE,
            Context::sin_certified_with_limit as Operation,
            Context::cos_certified_with_limit as Operation,
        ),
        (
            pi,
            -Decimal::ONE,
            Context::cos_certified_with_limit,
            Context::sin_certified_with_limit,
        ),
    ] {
        let x = arg.parse()?;
        assert_eq!(easy(&mut cx, &x, 32), want);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert!(hard(&mut cx, &x, 32).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        cx.raise(Status::OVERFLOW);
        let (a, b) = cx.sin_cos_certified_with_limit(&x, 32);
        assert!(a.is_nan() && b.is_nan());
        assert_eq!(cx.check(), Err(Status::INSUFFICIENT_STORAGE));
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
        let (a, b) = cx.sin_cos_certified_with_limit(&x, 128);
        assert!(a.is_finite() && b.is_finite());
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    Ok(())
}

#[test]
fn limits() -> Test {
    let mut cx = Context::new(3)?;
    for arg in ["1e1572865", "-10e1572864", "1e999999999999999999"] {
        let x = arg.parse()?;
        let (s, c) = cx.sin_cos_certified_with_limit(&x, usize::MAX);
        assert!(s.is_nan() && c.is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for value in ["1", "1e-3000"] {
        let x = value.parse()?;
        assert!(cx.sin_certified_with_limit(&x, 2).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert!(cx.cos_certified_with_limit(&x, 2).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    for mut cx in [Context::UNLIMITED, Context::new(100_001)?] {
        let (s, c) = cx.sin_cos_certified_with_limit(&Decimal::ONE, usize::MAX);
        assert!(s.is_nan() && c.is_nan());
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn long_tails_and_tiny_cells() -> Test {
    // At p=6, sin moves an input just above this midpoint below it.
    // A larger perturbation survives. Cosine is within 10^-39 of one.
    let near = format!("1.234565{}1e-20", "0".repeat(10_000)).parse()?;
    let far: Decimal = "1.23456500000000000000000000000000001e-20".parse()?;
    let mut cx = Context::new(6)?;
    for (x, expected) in [(&near, "1.23456e-20"), (&far, "1.23457e-20")] {
        let want: Decimal = expected.parse()?;
        for (argument, sine) in [(x.clone(), want.clone()), (-x, -want)] {
            let (s, c) = cx.sin_cos_certified_with_limit(&argument, 128);
            assert_eq!(s, sine);
            assert_eq!(c, Decimal::ONE);
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    // A failed sine must not leak the successful cosine's conditions.
    let (s, c) = cx.sin_cos_certified_with_limit(&near, 6);
    assert!(s.is_nan() && c.is_nan());
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    assert_eq!(cx.cos_certified_with_limit(&near, 6), Decimal::ONE);
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);

    let tiny: Decimal = "1e-999999999999999999".parse()?;
    for sign in [false, true] {
        let x = tiny.clone().with_sign(sign);
        cx.rounding = Rounding::Down;
        let (s, c) = cx.sin_cos_certified_with_limit(&x, 6);
        assert_eq!(s.is_sign_negative(), sign);
        assert!(s.abs() < tiny && !s.is_zero());
        assert_eq!(c, Decimal::new(999_999, 6));
        assert_eq!(
            cx.clear_status(),
            Status::INEXACT | Status::ROUNDED | Status::SUBNORMAL | Status::UNDERFLOW
        );
    }
    Ok(())
}

#[test]
fn equivalent_long_input_prefixes() -> Test {
    // Discard more than the entire fractional budget before reduction.
    // The last digit changes the angle by less than 10^-100000.
    let x = format!("1.{}1", "0".repeat(100_000)).parse()?;
    for mode in MODES {
        let mut cx = Context::new(16)?.with_rounding(mode);
        let (s, c) = cx.sin_cos_certified_with_limit(&x, 32);
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        let (a, b) = cx.sin_cos_certified(&Decimal::ONE);
        assert!(s.total_cmp(&a).is_eq());
        assert!(c.total_cmp(&b).is_eq());
    }
    Ok(())
}
