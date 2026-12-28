//! Inverse sine and cosine endpoints, tiny corrections and budgets.

use numkit::{Context, Decimal, Rounding, Status};

use super::{MODES, Test};

#[test]
fn exact_zeros() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    for (x, exponent, flags) in [
        ("-0.000", -3, Status::EMPTY),
        ("-0e-1234", -4, Status::CLAMPED),
        ("0e1234", -2, Status::CLAMPED),
    ] {
        let x: Decimal = x.parse()?;
        let y = cx.asin_certified_with_limit(&x, 0);
        assert!(y.is_zero());
        assert_eq!(y.is_sign_negative(), x.is_sign_negative());
        assert_eq!(y.exponent(), exponent);
        assert_eq!(cx.clear_status(), flags);
    }
    for (mut context, exponent, flags) in [
        (cx, -2, Status::CLAMPED),
        (Context::UNLIMITED, 0, Status::EMPTY),
        (Context::DEFAULT, 0, Status::EMPTY),
    ] {
        let z = context.acos_certified_with_limit(&"1.000".parse()?, 0);
        assert!(z.is_zero());
        assert!(!z.is_sign_negative());
        assert_eq!(z.exponent(), exponent);
        assert_eq!(context.status(), flags);
    }
    Ok(())
}

#[test]
fn pi_multiples() -> Test {
    let half: Decimal = "1.570796326794896619231321691639751442098584699688".parse()?;
    let pi: Decimal = "3.141592653589793238462643383279502884197169399375".parse()?;
    for mode in MODES {
        for p in [1, 3, 16, 34] {
            let mut cx = Context::new(p)?.with_rounding(mode);
            for neg in [false, true] {
                let unit = Decimal::ONE.with_sign(neg);
                let zero = Decimal::ZERO.with_sign(neg);
                let want = cx.round(&half.clone().with_sign(neg));
                let flags = cx.clear_status();
                assert!(cx.asin_certified(&unit).total_cmp(&want).is_eq());
                assert_eq!(cx.clear_status(), flags);
                let want = cx.round(&half);
                let flags = cx.clear_status();
                assert!(cx.acos_certified(&zero).total_cmp(&want).is_eq());
                assert_eq!(cx.clear_status(), flags);
            }
            let want = cx.round(&pi);
            let flags = cx.clear_status();
            assert!(cx.acos_certified(&-Decimal::ONE).total_cmp(&want).is_eq());
            assert_eq!(cx.clear_status(), flags);
        }
    }
    Ok(())
}

#[test]
fn domain_checks_precede_budget() -> Test {
    let outside: Decimal = format!("1.{}1", "0".repeat(10_000)).parse()?;
    for op in [
        Context::acos_certified_with_limit,
        Context::asin_certified_with_limit,
    ] {
        let mut cx = Context::DEFAULT;
        for x in [
            &outside,
            &-&outside,
            &Decimal::INFINITY,
            &-Decimal::INFINITY,
        ] {
            assert!(op(&mut cx, x, 0).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert_eq!(op(&mut cx, &"-NaN7".parse()?, 0).to_string(), "-NaN7");
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(op(&mut cx, &"sNaN8".parse()?, 0).to_string(), "NaN8");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        for mut cx in [Context::UNLIMITED, Context::new(100_001)?] {
            assert!(op(&mut cx, &-Decimal::ONE, usize::MAX).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn tiny_outward_correction() -> Test {
    // For 0 < t < 1/2 the derivative of asin(t) − t is between t²/2
    // and t². Thus for u = 3 × 10^-n the correction is between
    // 4.5 × 10^(-3n) and 9 × 10^(-3n).
    for n in [32, 250] {
        let u = Decimal::new(3, n);
        let mut exact = Context::UNLIMITED;
        let left = exact.add(&u, &Decimal::new(4, 3 * n));
        let right = exact.add(&u, &Decimal::new(9, 3 * n));
        assert!(u < left && left < right);
        for mode in MODES {
            for p in [1, 3, 7, 19] {
                let mut cx = Context::new(p)?.with_rounding(mode);
                for (x, lo, hi) in [(&u, left.clone(), right.clone()), (&-&u, -&right, -&left)] {
                    let want = cx.round(&lo);
                    let flags = cx.clear_status();
                    assert!(want.total_cmp(&cx.round(&hi)).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                    let got = cx.asin_certified_with_limit(x, p);
                    assert!(got.total_cmp(&want).is_eq());
                    assert_eq!(cx.clear_status(), flags);
                }
            }
        }
    }
    // At the smallest normal input the result stays normal.
    let u: Decimal = "1e-999999999999999999".parse()?;
    let mut cx = Context::DEFAULT.with_rounding(Rounding::Ceiling);
    assert!(cx.asin_certified_with_limit(&u, 16) > u);
    assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
    Ok(())
}

#[test]
fn crossing_a_midpoint() -> Test {
    // The output midpoint is 1.234565e-20 at p=6.
    let mut cx = Context::new(6)?;
    let near = format!("1.234564{}e-20", "9".repeat(10_000)).parse()?;
    let far: Decimal = "1.23456499999999999999999999999999999e-20".parse()?;
    for (x, expected) in [(&near, "1.23457e-20"), (&far, "1.23456e-20")] {
        let expected: Decimal = expected.parse()?;
        for (argument, want) in [(x.clone(), expected.clone()), (-x, -expected)] {
            assert_eq!(cx.asin_certified(&argument), want);
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
        }
    }
    Ok(())
}

#[test]
fn near_endpoints() -> Test {
    let x: Decimal = format!("0.{}", "9".repeat(300)).parse()?;
    let mut cx = Context::new(16)?.with_traps(Status::INEXACT | Status::INSUFFICIENT_STORAGE);
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|c| c.acos_certified_with_limit(&x, 64)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    // acos(1 − ε) = √(2ε) (1 + O(ε)).
    assert_eq!(
        cx.acos_certified_with_limit(&x, 1024),
        "1.414213562373095e-150".parse()?
    );
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    for arg in [&x, &-&x] {
        for op in [
            Context::acos_certified_with_limit,
            Context::asin_certified_with_limit,
        ] {
            let mut cx = Context::new(1)?;
            assert!(op(&mut cx, arg, 1).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}
