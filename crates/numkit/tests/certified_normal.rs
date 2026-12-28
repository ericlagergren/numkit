//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

mod certified_gaussian;

use certified_gaussian::{Function, MODES, Test, inexact};

#[test]
fn directed_mpfr() -> Test {
    certified_gaussian::check(include_str!("certified_normal.txt"), 1230)
}

const CDF: Function = Context::normal_cdf_certified_with_limit;
const SF: Function = Context::normal_sf_certified_with_limit;
const PDF: Function = Context::normal_pdf_certified_with_limit;

#[test]
fn special_values_and_budget() -> Test {
    for (f, neg, pos) in [(CDF, 0, 1), (SF, 1, 0), (PDF, 0, 0)] {
        let mut cx = Context::new(5)?.with_exponents(-2, 1)?.with_clamp(true);
        for (x, value) in [(-Decimal::INFINITY, neg), (Decimal::INFINITY, pos)] {
            let expected = cx.round(&Decimal::from(value));
            let flags = cx.clear_status();
            assert!(f(&mut cx, &x, 0).total_cmp(&expected).is_eq());
            assert_eq!(cx.clear_status(), flags);
        }
        assert_eq!(f(&mut cx, &"-NaN7".parse()?, 0).to_string(), "-NaN7");
        assert_eq!(cx.clear_status(), Status::EMPTY);
        assert_eq!(f(&mut cx, &"-sNaN9".parse()?, 0).to_string(), "-NaN9");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        for x in ["1e-100", "1e100", "-1.0"] {
            assert!(f(&mut cx, &x.parse()?, 4).is_nan());
            assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        }
        for mut cx in [Context::UNLIMITED, Context::new(4097)?] {
            assert!(f(&mut cx, &Decimal::ONE, usize::MAX).is_nan());
            assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
        }
    }
    Ok(())
}

#[test]
fn signed_zero_and_peak() -> Test {
    for x in ["-0.00", "0E+999999999999999999", "-0E-999999999999999999"] {
        let x = x.parse()?;
        let mut exact = Context::UNLIMITED;
        for f in [CDF, SF] {
            assert_eq!(f(&mut exact, &x, 0).to_string(), "0.5");
            assert_eq!(exact.status(), Status::EMPTY);
        }
        assert!(exact.normal_pdf_certified(&x).is_nan());
        assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
        let mut cx = Context::new(16)?;
        assert!(PDF(&mut cx, &x, 0).is_nan());
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(
            cx.normal_pdf_certified(&x).to_string(),
            "0.3989422804014327"
        );
        assert_eq!(cx.clear_status(), inexact());
    }
    Ok(())
}

#[test]
fn half_midpoint_and_limiting_cells() -> Test {
    // At p=1 and Emin=0, the center is a midpoint and the two
    // displacements must remain strictly on their respective sides.
    for mode in MODES {
        for p in [1, 4] {
            let mut cx = Context::new(p)?
                .with_exponents(0, 0)?
                .with_rounding(mode)
                .with_clamp(true);
            for (f, input, proxy) in [
                (CDF, "0", "0.5"),
                (SF, "-0", "0.5"),
                (CDF, "-1e-999999999999999999", "0.49999999"),
                (SF, "1e-999999999999999999", "0.49999999"),
                (CDF, "1e-999999999999999999", "0.50000001"),
                (SF, "-1e-999999999999999999", "0.50000001"),
                (CDF, "20", "0.99999999"),
                (SF, "-20", "0.99999999"),
                (CDF, "3e9", "0.99999999"),
                (SF, "-1e999999999999999999", "0.99999999"),
            ] {
                let expected = cx.round(&proxy.parse()?);
                let flags = cx.clear_status();
                let actual = f(&mut cx, &input.parse()?, p);
                assert!(
                    actual.total_cmp(&expected).is_eq(),
                    "{input} {mode:?} {actual} vs {expected}"
                );
                assert_eq!(cx.clear_status(), flags, "{input} {mode:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn rounding_inside_the_enclosure() -> Test {
    // The inverse survival point for 0.125 lies within 10^-80 of x.
    // Enclosing the rounded answer cannot establish INEXACT.
    let x: Decimal =
        "1.15034938037600817829676531083058533654439506738588097362179885830807959875628995715668"
            .parse()?;
    let mut cx = Context::new(3)?;
    cx.traps = Status::INEXACT | Status::INSUFFICIENT_STORAGE;
    cx.raise(Status::OVERFLOW);
    assert_eq!(
        cx.checked(|c| SF(c, &x, 32)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        cx.clear_status(),
        Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
    );
    assert_eq!(SF(&mut cx, &x, 192).to_string(), "0.125");
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(cx.clear_status(), inexact());
    Ok(())
}

#[test]
fn direct_extreme_tails() -> Test {
    // At 100 decimal places the two Mills bounds φ(x)(1−1/x²)/x
    // and φ(x)/x agree at destination precision. The density and
    // survival probability cross the subnormal boundary separately.
    let mut cx = Context::new(16)?;
    let subnormal = inexact() | Status::SUBNORMAL | Status::UNDERFLOW;
    for (f, x, expected, flags) in [
        (
            SF,
            "2145966026.289347227",
            "1.111662091117743E-999999999999999998",
            inexact(),
        ),
        (
            CDF,
            "-2145966026.289347230",
            "1.7783989173125E-1000000000000000001",
            subnormal,
        ),
        (
            PDF,
            "2145966026.289347238",
            "1.335987512869932E-999999999999999999",
            inexact(),
        ),
        (
            PDF,
            "-2145966026.289347239",
            "1.56250420702568E-1000000000000000000",
            subnormal,
        ),
    ] {
        assert_eq!(f(&mut cx, &x.parse()?, 128).to_string(), expected, "{x}");
        assert_eq!(cx.clear_status(), flags);
    }
    for magnitude in [
        "2145966027",
        "2999999999.9999",
        "3e9",
        "1e999999999999999999",
    ] {
        let x: Decimal = magnitude.parse()?;
        let negative = -&x;
        for mode in MODES {
            cx.rounding = mode;
            for (f, arg) in [(SF, &x), (CDF, &negative), (PDF, &x)] {
                let value = f(&mut cx, arg, 128);
                let up = matches!(
                    mode,
                    Rounding::Ceiling | Rounding::Up | Rounding::ZeroFiveUp
                );
                assert_eq!(value.exponent(), cx.etiny());
                assert_eq!(value.is_zero(), !up);
                assert!(!value.is_sign_negative());
                assert_eq!(
                    cx.clear_status(),
                    if up {
                        subnormal
                    } else {
                        subnormal | Status::CLAMPED
                    }
                );
            }
        }
    }
    Ok(())
}

#[test]
fn long_inputs_and_symmetries() -> Test {
    let x: Decimal = format!("6.{}1", "0".repeat(10_000)).parse()?;
    let negative = -&x;
    for mode in MODES {
        let mut cx = Context::new(18)?.with_rounding(mode);
        for (f, g) in [(CDF, SF), (SF, CDF), (PDF, PDF)] {
            let a = f(&mut cx, &x, 88);
            assert!(a.is_finite());
            assert_eq!(cx.clear_status(), inexact());
            let b = g(&mut cx, &negative, 88);
            assert!(a.total_cmp(&b).is_eq());
            assert_eq!(cx.clear_status(), inexact());
        }
    }
    Ok(())
}
