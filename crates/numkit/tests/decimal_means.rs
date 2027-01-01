//! Exact reference fractions and exponent boundaries for binary means.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{Context, Decimal, Rounding, Status};

type Test = Result<(), Box<dyn std::error::Error>>;

const MODES: [Rounding; 10] = [
    Rounding::HalfEven,
    Rounding::HalfUp,
    Rounding::HalfDown,
    Rounding::HalfCeiling,
    Rounding::HalfFloor,
    Rounding::Up,
    Rounding::Down,
    Rounding::Floor,
    Rounding::Ceiling,
    Rounding::ZeroFiveUp,
];

#[test]
fn rational_checks() -> Test {
    for (p, x, y) in [
        (1, "1", "3"),
        (3, "0.6225", "1e25"),
        (7, "0.5", "1e50"),
        (5, "3.1415", "0.0027"),
        (14, "2.7635", "81.13450"),
        (50, "0.00012", "1e103"),
        (71, "1.00000001", "9.99e12"),
    ] {
        let (x, y): (Decimal, Decimal) = (x.parse()?, y.parse()?);
        let (a, b) = (x.to_rational()?, y.to_rational()?);
        let product = &a * &b;
        let harmonic = (&product + &product).checked_div(&(&a + &b))?;
        let mut cx = Context::new(p)?;
        for mode in MODES {
            cx.rounding = mode;
            let expected = harmonic.to_decimal(&mut cx);
            cx.clear_status();
            assert_eq!(cx.harmonic_mean(&x, &y), expected);
            assert_eq!(cx.harmonic_mean(&y, &x), expected);
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
        cx.rounding = Rounding::Floor;
        let lo = cx.geometric_mean(&x, &y);
        cx.rounding = Rounding::Ceiling;
        let hi = cx.geometric_mean(&y, &x);
        assert_eq!(cx.next_plus(&lo), hi);
        let (l, h) = (lo.to_rational()?, hi.to_rational()?);
        assert!(&l * &l < product && &h * &h > product);
    }
    Ok(())
}

#[test]
fn ties_and_exact_results() -> Test {
    for mode in MODES {
        let mut cx = Context::new(1)?.with_rounding(mode);
        let expected = cx.round(&Decimal::new(15, 1));
        cx.clear_status();
        assert_eq!(
            cx.geometric_mean(&Decimal::ONE, &Decimal::new(225, 2)),
            expected
        );
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
        assert_eq!(cx.harmonic_mean(&Decimal::ONE, &Decimal::from(3)), expected);
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    let mut cx = Context::UNLIMITED;
    let (x, y) = (Decimal::from(2), Decimal::from(8));
    assert_eq!(cx.geometric_mean(&x, &y), Decimal::from(4));
    assert_eq!(cx.harmonic_mean(&x, &y), Decimal::new(32, 1));
    assert_eq!(cx.status(), Status::EMPTY);
    assert!(cx.geometric_mean(&x, &Decimal::ONE).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert!(cx.harmonic_mean(&x, &Decimal::ONE).is_nan());
    assert_eq!(cx.status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn no_intermediate_range_errors() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    for (a, b, g, h) in [(400, 900, 600, 554), (800, 900, 849, 847)] {
        let (x, y) = (Decimal::from(a), Decimal::from(b));
        assert_eq!(cx.geometric_mean(&x, &y), Decimal::from(g));
        assert_eq!(cx.harmonic_mean(&x, &y), Decimal::from(h));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
    let tiny = Decimal::new(1, 4);
    assert_eq!(cx.geometric_mean(&tiny, &tiny), tiny);
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);
    assert_eq!(cx.harmonic_mean(&tiny, &tiny), tiny);
    assert_eq!(cx.clear_status(), Status::SUBNORMAL);

    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    let lo: Decimal = "1e-999999999999999999".parse()?;
    let hi: Decimal = "1e999999999999999999".parse()?;
    for x in [&lo, &hi] {
        assert_eq!(cx.geometric_mean(x, x), *x);
        assert_eq!(cx.harmonic_mean(x, x), *x);
    }
    assert_eq!(cx.geometric_mean(&lo, &hi), Decimal::ONE);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(
        cx.harmonic_mean(&lo, &hi),
        "1.99e-999999999999999999".parse()?
    );
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    let mut exact = Context::UNLIMITED;
    assert!(exact.harmonic_mean(&lo, &hi).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn domains_and_budget() -> Test {
    let mut cx = Context::new(7)?;
    for x in [Decimal::ZERO, -Decimal::ZERO] {
        for y in [-Decimal::ZERO, Decimal::ONE] {
            let g = cx.geometric_mean(&x, &y);
            let h = cx.harmonic_mean(&x, &y);
            assert!(g.is_zero() && !g.is_sign_negative());
            assert!(h.is_zero() && !h.is_sign_negative());
        }
    }
    assert_eq!(cx.status(), Status::EMPTY);
    for x in [-Decimal::ONE, Decimal::INFINITY] {
        assert!(cx.geometric_mean(&Decimal::ZERO, &x).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(cx.harmonic_mean(&x, &Decimal::ZERO).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    let quiet: Decimal = "-NaN1".parse()?;
    let signal: Decimal = "sNaN2".parse()?;
    assert_eq!(cx.geometric_mean(&quiet, &signal).to_string(), "NaN2");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(cx.harmonic_mean(&quiet, &Decimal::ONE).to_string(), "-NaN1");
    assert_eq!(cx.status(), Status::EMPTY);

    let mut large = Context::new(100_001)?;
    large.traps = Status::INSUFFICIENT_STORAGE;
    for _ in 0..2 {
        // 2/(1/2 + 1) = 4/3
        let mean = large.checked(|c| c.harmonic_mean(&Decimal::ONE, &Decimal::from(2)))?;
        assert_eq!(mean, large.div(&Decimal::from(4), &Decimal::from(3)));
    }
    Ok(())
}
