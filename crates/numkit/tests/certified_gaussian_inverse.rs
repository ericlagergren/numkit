//! Independent forward bisection and directed inverse checks.
#![cfg(feature = "alloc")]

mod certified_gaussian;

use certified_gaussian::{Function, MODES, Test, inexact};
use numkit::{Context, Decimal, Rounding, Status};

const ERF: Function = Context::erf_inv_certified_with_limit;
const ERFC: Function = Context::erfc_inv_certified_with_limit;
const NORMAL: Function = Context::normal_inv_certified_with_limit;

#[test]
fn directed_mpfr() -> Test {
    certified_gaussian::check(include_str!("certified_gaussian_inverse.txt"), 690)
}

#[test]
fn exact_centers_poles_and_domain() -> Test {
    for (f, a, b, neg, center, output, low, high) in [
        (ERF, "-1", "1", true, "-0.00", "-0.00", "-1.0001", "1.0001"),
        (ERFC, "-0", "2", false, "1.000", "0", "-1e-100", "2.0001"),
        (NORMAL, "-0", "1", true, "0.500", "0", "-1e-100", "1.0001"),
    ] {
        let mut cx = Context::UNLIMITED;
        let x = center.parse()?;
        let exact = f(&mut cx, &x, 0);
        assert_eq!(exact.to_string(), output);
        assert_eq!(cx.status(), Status::EMPTY);
        let mut clipped = Context::new(8)?.with_exponents(-2, 1)?.with_clamp(true);
        assert_eq!(f(&mut clipped, &x, 0).exponent(), -6);
        assert_eq!(clipped.status(), Status::CLAMPED);
        for (text, negative) in [(a, neg), (b, !neg)] {
            let answer = f(&mut cx, &text.parse()?, 0);
            assert!(answer.is_infinite());
            assert_eq!(answer.is_sign_negative(), negative);
            assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
        }
        for text in [low, high, "-Infinity", "Infinity"] {
            assert!(f(&mut cx, &text.parse()?, 0).is_nan());
            assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        }
        assert_eq!(f(&mut cx, &"-NaN7".parse()?, 0).to_string(), "-NaN7");
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(f(&mut cx, &"sNaN3".parse()?, 0).to_string(), "NaN3");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        for mut cx in [Context::UNLIMITED, Context::new(513)?] {
            assert!(f(&mut cx, &"0.125".parse()?, usize::MAX).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn exact_long_complements() -> Test {
    // The directed MPFR witnesses for erfc⁻¹(10^-10000) and Φ⁻¹(10^-10000)
    // also determine these reflected cases after **exact** subtraction.
    let nines = "9".repeat(10_000);
    let zeros = "0".repeat(9_999);
    let mut cx = Context::new(16)?;
    for (f, x, expected) in [
        (ERF, format!("0.{nines}"), "151.7242778146162"),
        (ERFC, format!("1.{nines}"), "-151.7242778146162"),
        (NORMAL, format!("0.{nines}"), "214.5673010793615"),
        (ERFC, format!("0.{nines}"), "8.862269254527580E-10001"),
        (ERFC, format!("1.{zeros}1"), "-8.862269254527580E-10001"),
        (
            NORMAL,
            format!("0.4{}", &nines[..9_999]),
            "-2.506628274631001E-10000",
        ),
        (
            NORMAL,
            format!("0.5{}1", &zeros[..9_998]),
            "2.506628274631001E-10000",
        ),
    ] {
        let actual = f(&mut cx, &x.parse()?, 96);
        assert_eq!(actual.to_string(), expected);
        assert_eq!(cx.clear_status(), inexact());
    }
    Ok(())
}

#[test]
fn extreme_tails_and_signed_underflow() -> Test {
    // The directed forward tests bound the roots between the two nearby
    // positive arguments in each pair, which agree to 16 rounded digits.
    // erfc: 1517427129.385146342 and 1517427129.385146343
    // normal survival: 2145966026.289347227 and 2145966026.289347230
    let x = "1e-999999999999999999".parse()?;
    let mut cx = Context::new(16)?;
    assert_eq!(cx.erfc_inv_certified(&x).to_string(), "1517427129.385146");
    assert_eq!(cx.clear_status(), inexact());
    assert_eq!(
        cx.normal_inv_certified(&x).to_string(),
        "-2145966026.289347"
    );
    assert_eq!(cx.clear_status(), inexact());
    assert_eq!(
        cx.erf_inv_certified(&x).to_string(),
        "8.86226925452758E-1000000000000000000"
    );
    assert_eq!(
        cx.clear_status(),
        inexact() | Status::SUBNORMAL | Status::UNDERFLOW
    );
    for (f, arg, neg) in [
        (ERF, "-1e-999999999999999999", true),
        (ERF, "1e-999999999999999999", false),
        (ERFC, "1.00000000000000000001", true),
        (ERFC, "0.99999999999999999999", false),
        (NORMAL, "0.49999999999999999999", true),
        (NORMAL, "0.50000000000000000001", false),
    ] {
        let value = arg.parse()?;
        let proxy = Decimal::new(if neg { -1 } else { 1 }, 9);
        for mode in MODES {
            let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_rounding(mode);
            let expected = cx.round(&proxy);
            let flags = cx.clear_status();
            assert!(f(&mut cx, &value, 4).total_cmp(&expected).is_eq());
            assert_eq!(cx.clear_status(), flags);
        }
    }
    Ok(())
}

#[test]
fn budget_and_interior_projection() -> Test {
    // These targets lie just below and above erfc(0.125).
    for x in [
        "0.85968379519866618260697055347837660181302041685015452688582697356",
        "0.85968379519866618260697055347837660181302041685015452688582697358",
    ] {
        let x = x.parse()?;
        let mut cx = Context::new(3)?;
        cx.traps = Status::INEXACT | Status::INSUFFICIENT_STORAGE;
        cx.raise(Status::OVERFLOW);
        assert_eq!(
            cx.checked(|c| ERFC(c, &x, 40)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
        assert_eq!(
            cx.clear_status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
        assert_eq!(ERFC(&mut cx, &x, 160).to_string(), "0.125");
        assert_eq!(cx.check(), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), inexact());
    }
    for f in [ERF, ERFC, NORMAL] {
        let mut cx = Context::new(16)?;
        assert!(f(&mut cx, &Decimal::new(1, 1), 15).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn high_precision_bracket_and_sign() -> Test {
    let mut cx = Context::new(512)?.with_rounding(Rounding::Floor);
    let y = cx.normal_inv_certified(&Decimal::new(25, 2));
    assert_eq!(y.precision(), 512);
    assert!(
        y.to_string()
            .starts_with("-0.67448975019608174320222701454130718538690441504986")
    );
    assert_eq!(cx.clear_status(), inexact());
    cx.rounding = Rounding::Ceiling;
    let z = cx.normal_inv_certified(&Decimal::new(75, 2));
    assert!(y.total_cmp(&-z).is_eq());
    assert_eq!(cx.clear_status(), inexact());
    Ok(())
}

#[test]
fn directed_overflow_after_sign_restore() -> Test {
    let tail = "1e-10000".parse()?;
    for (f, proxy) in [(ERFC, 151), (NORMAL, -214)] {
        for mode in MODES {
            let mut cx = Context::new(3)?.with_exponents(-2, 1)?.with_rounding(mode);
            let expected = cx.round(&Decimal::from(proxy));
            let flags = cx.clear_status();
            assert_eq!(flags, inexact() | Status::OVERFLOW);
            let value = f(&mut cx, &tail, 64);
            assert!(
                value.total_cmp(&expected).is_eq(),
                "{mode:?} {value} vs {expected}"
            );
            assert_eq!(cx.clear_status(), flags);
        }
    }
    Ok(())
}
