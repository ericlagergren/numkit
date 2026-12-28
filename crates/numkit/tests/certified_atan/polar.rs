//! Signed polar axes, extreme ratios and unresolved projections.

use numkit::{Context, Decimal, Rounding, Status};

use super::{MODES, Test};

#[test]
fn signed_axes_and_diagonals() -> Test {
    let quarter = "0.785398163397448309615660845819875721049292349844";
    let half = "1.570796326794896619231321691639751442098584699688";
    let three_quarters = "2.356194490192344928846982537459627163147877049531";
    let pi = "3.141592653589793238462643383279502884197169399375";
    for (v, u, target) in [
        ("0", "0", "0"),
        ("0", "-0", pi),
        ("0", "2", "0"),
        ("0", "-2", pi),
        ("0", "Infinity", "0"),
        ("0", "-Infinity", pi),
        ("1", "-0", half),
        ("1", "0", half),
        ("1", "Infinity", "0"),
        ("1", "-Infinity", pi),
        ("Infinity", "-Infinity", three_quarters),
        ("Infinity", "Infinity", quarter),
        ("Infinity", "-2", half),
        ("Infinity", "1", half),
        ("Infinity", "0", half),
        ("10.0", "10", quarter),
        ("10", "-10.0", three_quarters),
    ] {
        let x: Decimal = u.parse()?;
        for neg in [false, true] {
            let y = v.parse::<Decimal>()?.with_sign(neg);
            let expected = target.parse::<Decimal>()?.with_sign(neg);
            for mode in MODES {
                let mut cx = Context::new(4)?
                    .with_exponents(-1, 1)?
                    .with_clamp(true)
                    .with_rounding(mode);
                let want = cx.round(&expected);
                let flags = cx.clear_status();
                let budget = if expected.is_zero() { 0 } else { 40 };
                let got = cx.atan2_certified_with_limit(&y, &x, budget);
                assert!(
                    got.total_cmp(&want).is_eq(),
                    "{y} {x} {mode:?} {got} {want}"
                );
                assert_eq!(cx.clear_status(), flags);
                if expected.is_zero() {
                    assert_eq!(got.exponent(), -2);
                    assert_eq!(got.is_sign_negative(), neg);
                    assert_eq!(flags, Status::CLAMPED);
                }
            }
        }
    }
    Ok(())
}

#[test]
fn extreme_exponent_gaps() -> Test {
    let big: Decimal = "1e999999999999999999".parse()?;
    let small: Decimal = "1e-999999999999999999".parse()?;
    for (v, u, reference) in [
        (small.clone(), big.clone(), "1e-20"),
        (small.clone(), -&big, "3.14159265358979323846"),
        (big.clone(), small.clone(), "1.57079632679489661923"),
        (big, -small, "1.57079632679489661923"),
    ] {
        for neg in [false, true] {
            let y = v.clone().with_sign(neg);
            let expected = reference.parse::<Decimal>()?.with_sign(neg);
            for mode in MODES {
                let mut cx = Context::new(4)?.with_exponents(-3, 3)?.with_rounding(mode);
                let want = cx.round(&expected);
                let flags = cx.clear_status();
                let got = cx.atan2_certified_with_limit(&y, &u, 24);
                assert!(got.total_cmp(&want).is_eq(), "{y} {u} {mode:?}");
                assert_eq!(cx.clear_status(), flags);
            }
        }
    }
    Ok(())
}

#[test]
fn a_tiny_exact_quotient_can_be_a_midpoint() -> Test {
    // |y/x| = 1.2345e-100 is a midpoint, but atan is just below it.
    // A perturbation of 10^-150 survives the cubic correction and
    // changes the rounded answer. One of 10^-350 does not.
    let mut exact = Context::UNLIMITED;
    let tie: Decimal = "3.7035e-100".parse()?;
    let x = Decimal::from(3);
    let mut cx = Context::new(4)?.with_rounding(Rounding::HalfUp);
    for (y, expected, budget) in [
        (tie.clone(), "1.234e-100", 4),
        (exact.sub(&tie, &Decimal::new(1, 150)), "1.234e-100", 80),
        (exact.add(&tie, &Decimal::new(1, 150)), "1.235e-100", 80),
        (exact.add(&tie, &Decimal::new(1, 350)), "1.234e-100", 450),
    ] {
        for neg in [false, true] {
            let y = y.clone().with_sign(neg);
            let want = expected.parse::<Decimal>()?.with_sign(neg);
            if budget == 450 {
                assert!(cx.atan2_certified_with_limit(&y, &x, 80).is_nan());
                assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
            }
            let got = cx.atan2_certified_with_limit(&y, &x, budget);
            assert!(got.total_cmp(&want).is_eq(), "{got} {want}");
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn nan_propagation_and_quotas() -> Test {
    let mut cx = Context::new(7)?.with_traps(Status::INSUFFICIENT_STORAGE);
    let q: Decimal = "-NaN7".parse()?;
    let s: Decimal = "sNaN8".parse()?;
    assert_eq!(cx.atan2_certified_with_limit(&q, &s, 0).to_string(), "NaN8");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(
        cx.atan2_certified_with_limit(&q, &Decimal::ONE, 0)
            .to_string(),
        "-NaN7"
    );
    assert_eq!(cx.status(), Status::EMPTY);
    cx.raise(Status::SUBNORMAL);
    for (y, x) in [
        (Decimal::ONE, Decimal::ZERO),
        (-Decimal::ZERO, -Decimal::ZERO),
        (Decimal::INFINITY, Decimal::INFINITY),
        (Decimal::new(1, 200), Decimal::ONE),
    ] {
        assert_eq!(
            cx.checked(|c| c.atan2_certified_with_limit(&y, &x, 6)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
    }
    assert_eq!(
        cx.status(),
        Status::SUBNORMAL | Status::INSUFFICIENT_STORAGE
    );
    let mut exact = Context::UNLIMITED;
    assert!(exact.atan2_certified(&Decimal::ONE, &Decimal::ONE).is_nan());
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
