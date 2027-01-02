//! Independent MPFR bounds, resource exhaustion and exceptional conditions.
#![cfg(feature = "apd")]

use numkit::{Context, Decimal, Rounding, Status};

mod certified_gaussian;

use certified_gaussian::{Function, MODES, Test, inexact};

#[test]
fn directed_mpfr() -> Test {
    certified_gaussian::check(include_str!("certified_erf.txt"), 1040)
}

#[test]
fn above_historical_precision_limits() -> Test {
    certified_gaussian::check_modes(
        include_str!("certified_gaussian_precision.txt"),
        10,
        &[Rounding::HalfEven],
    )
}

const ERF: Function = Context::erf_certified;
const ERFC: Function = Context::erfc_certified;

#[test]
fn exact_inputs_and_storage_status() -> Test {
    for (f, input, output) in [
        (ERF, "-0.00", "-0.00"),
        (ERF, "0E+3", "0E+3"),
        (ERF, "Infinity", "1"),
        (ERF, "-Infinity", "-1"),
        (ERFC, "0E-2", "1"),
        (ERFC, "-0.0", "1"),
        (ERFC, "Infinity", "0"),
        (ERFC, "-Infinity", "2"),
    ] {
        let x = input.parse()?;
        let exact: Decimal = output.parse()?;
        let mut cx = Context::UNLIMITED;
        assert!(f(&mut cx, &x).total_cmp(&exact).is_eq());
        assert_eq!(cx.status(), Status::EMPTY);
        let mut cx = Context::new(5)?.with_exponents(-2, 1)?.with_clamp(true);
        let expected = cx.round(&exact);
        let flags = cx.clear_status();
        assert!(f(&mut cx, &x).total_cmp(&expected).is_eq());
        assert_eq!(cx.clear_status(), flags);
    }
    for f in [ERF, ERFC] {
        let mut cx = Context::new(9)?;
        assert_eq!(f(&mut cx, &"-NaN5".parse()?).to_string(), "-NaN5");
        assert_eq!(cx.status(), Status::EMPTY);
        assert_eq!(f(&mut cx, &"sNaN3".parse()?).to_string(), "NaN3");
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        let mut exact = Context::UNLIMITED.with_traps(Status::INSUFFICIENT_STORAGE);
        exact.raise(Status::OVERFLOW);
        assert_eq!(
            exact.checked(|c| f(c, &Decimal::ONE)),
            Err(Status::INSUFFICIENT_STORAGE)
        );
        assert_eq!(
            exact.status(),
            Status::OVERFLOW | Status::INSUFFICIENT_STORAGE
        );
    }
    Ok(())
}

#[test]
fn exhausted_workspace_is_reported() -> Test {
    // No allocator can supply the working grid at this precision.
    for f in [
        ERF,
        ERFC,
        Context::normal_cdf_certified,
        Context::normal_sf_certified,
        Context::normal_pdf_certified,
        Context::erf_inv_certified,
        Context::erfc_inv_certified,
        Context::normal_inv_certified,
    ] {
        let mut cx = Context::new(Context::MAX_PRECISION)?;
        assert!(f(&mut cx, &Decimal::new(3, 1)).is_nan());
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn rounded_interior_needs_refinement() -> Test {
    // The first pair of adjacent inputs in the MPFR boundary vectors.
    // Both erf values round to 0.125. At 40 places the enclosure
    // includes 0.125 itself, so INEXACT would be premature.
    for line in include_str!("certified_erf.txt").lines().skip(10).take(2) {
        let x = line.split_whitespace().nth(4).unwrap().parse()?;
        let mut cx = Context::new(3)?;
        cx.traps = Status::INSUFFICIENT_STORAGE | Status::INEXACT;
        cx.raise(Status::OVERFLOW);
        assert_eq!(cx.checked(|c| ERF(c, &x)), Err(Status::INEXACT));
        assert_eq!(cx.clear_status(), Status::OVERFLOW | inexact());
        assert_eq!(ERF(&mut cx, &x).to_string(), "0.125");
        assert_eq!(cx.clear_status(), inexact());
    }
    Ok(())
}

#[test]
fn limiting_cells() -> Test {
    // The exact answer lies strictly between the limiting integer
    // and the proxy, or in the same open half-ulp cell as the proxy.
    for (f, input, proxy) in [
        (ERF, "20", "0.99999999"),
        (ERF, "-20", "-0.99999999"),
        (ERF, "1e999999999999999999", "0.99999999"),
        (ERF, "-2e9", "-0.99999999"),
        (ERFC, "-20", "1.99999999"),
        (ERFC, "-2e9", "1.99999999"),
        (ERFC, "-1e-999999999999999999", "1.00000001"),
        (ERFC, "1e-999999999999999999", "0.99999999"),
    ] {
        let x = input.parse()?;
        let reference = proxy.parse()?;
        for mode in MODES {
            for emin in [0, -9] {
                let mut cx = Context::new(4)?
                    .with_exponents(emin, 0)?
                    .with_clamp(true)
                    .with_rounding(mode);
                let expected = cx.round(&reference);
                let flags = cx.clear_status();
                let actual = f(&mut cx, &x);
                assert!(
                    actual.total_cmp(&expected).is_eq(),
                    "{x} {mode:?}: {actual} {expected}"
                );
                assert_eq!(cx.clear_status(), flags, "{x} {mode:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn direct_tail_at_extreme_exponents() -> Test {
    // One integration by parts bounds the tail between A(1−1/(2x²))
    // and A=exp(−x²)/(x√π). Both bounds rounded with libmpdec at 105
    // places give the same 16-digit nearest result and tininess.
    let mut cx = Context::new(16)?;
    for (x, expected, tiny) in [
        ("1e9", "1.259784163845302E-434294481903251837", false),
        (
            "1517427129.385146342",
            "1.786060444604547E-999999999999999998",
            false,
        ),
        (
            "1517427129.385146343",
            "8.58767686236730E-1000000000000000000",
            true,
        ),
    ] {
        assert_eq!(cx.erfc_certified(&x.parse()?).to_string(), expected, "{x}");
        let flags = if tiny {
            inexact() | Status::SUBNORMAL | Status::UNDERFLOW
        } else {
            inexact()
        };
        assert_eq!(cx.clear_status(), flags);
    }
    for x in [
        "1517427130",
        "1999999999.999999999999",
        "2e9",
        "1e999999999999999999",
    ] {
        let x = x.parse()?;
        for mode in MODES {
            cx.rounding = mode;
            let y = ERFC(&mut cx, &x);
            assert_eq!(y.exponent(), cx.etiny());
            let up = matches!(
                mode,
                Rounding::Up | Rounding::Ceiling | Rounding::ZeroFiveUp
            );
            assert_eq!(y.is_zero(), !up);
            assert!(!y.is_sign_negative());
            let flags = inexact() | Status::SUBNORMAL | Status::UNDERFLOW;
            assert_eq!(
                cx.clear_status(),
                if up { flags } else { flags | Status::CLAMPED }
            );
        }
    }
    Ok(())
}

#[test]
fn tiny_erf_and_long_prefix() -> Test {
    let mut cx = Context::new(8)?;
    let x = "1e-999999999999999999".parse()?;
    assert_eq!(
        cx.erf_certified(&x).to_string(),
        "1.1283792E-999999999999999999"
    );
    assert_eq!(cx.clear_status(), inexact());
    let x = format!("0.{}9", "0".repeat(9_999)).parse()?;
    assert_eq!(cx.erf_certified(&x).to_string(), "1.0155413E-9999");
    assert_eq!(cx.clear_status(), inexact());
    let x = format!("3.{}1", "0".repeat(10_000)).parse()?;
    assert_eq!(ERFC(&mut cx, &x).to_string(), "0.000022090497");
    assert_eq!(cx.clear_status(), inexact());
    Ok(())
}
