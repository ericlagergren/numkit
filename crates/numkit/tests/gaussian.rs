//! Independent Gaussian reference values from tools/gaussian.py.
#[path = "support/fixtures.rs"]
mod fixtures;

use numkit::{Dpd128, Fixed64, Scaled128, d64, d256};
type Result = core::result::Result<(), Box<dyn std::error::Error>>;

#[test]
fn reference_values() -> Result {
    for line in fixtures::rows(include_str!("gaussian.txt"), 19, 0xbcf51bb55ee57d3b) {
        let mut fields = line.split_whitespace();
        let x = fields.next().ok_or("x")?;
        let e = fields.next().ok_or("erf")?;
        let c = fields.next().ok_or("erfc")?;
        assert!(fields.next().is_none());
        macro_rules! check {
            ($t:ty) => {{
                let value = x.parse::<$t>()?;
                assert_eq!(value.try_erf()?, e.parse::<$t>()?, "erf({x})");
                assert_eq!(value.try_erfc()?, c.parse::<$t>()?, "erfc({x})");
            }};
        }
        check!(d64);
        check!(Dpd128);
        check!(d256);
        #[cfg(feature = "alloc")]
        {
            use numkit::{Context, Decimal};
            let a = x.parse::<Decimal>()?;
            for digits in [7, 34, 100] {
                let mut cx = Context::new(digits)?;
                let expected_e = cx.round(&e.parse()?);
                let expected_c = cx.round(&c.parse()?);
                assert_eq!(cx.erf(&a), expected_e, "erf({x}) at {digits}");
                assert_eq!(cx.erfc(&a), expected_c, "erfc({x}) at {digits}");
            }
        }
    }
    Ok(())
}

#[test]
fn tails_and_special_values() -> Result {
    let x = "10".parse::<d64>()?;
    assert_eq!(x.try_erf()?, d64::ONE);
    assert!(x.try_erfc()? > d64::ZERO);
    assert_eq!(d64::INFINITY.try_erfc()?, d64::ZERO);
    assert_eq!((-d64::INFINITY).try_erfc()?, "2".parse()?);
    assert!(d64::NAN.try_erf()?.is_nan());
    assert!((-d64::ZERO).try_erf()?.is_sign_negative());
    assert_eq!(
        "1e-300".parse::<d64>()?.try_erf()?,
        "1.128379167095513e-300".parse()?
    );
    assert_eq!(
        Fixed64::<8>::from_raw(100_000_000).try_erf()?.raw(),
        84_270_079
    );
    assert_eq!(Scaled128::new(1, i32::MIN).try_erfc()?, Scaled128::ZERO);
    Ok(())
}

#[cfg(feature = "alloc")]
#[test]
fn guarded_limits() -> Result {
    use numkit::{Context, Decimal, Rounding, Status};
    let mut cx = Context::new(5)?.with_rounding(Rounding::Floor);
    let huge = "1e10000000".parse::<Decimal>()?;
    assert_eq!(cx.erf(&huge), "0.99999".parse()?);
    assert!(cx.status().contains(Status::INEXACT));
    assert_eq!(
        cx.erfc(&"1e-10000000".parse::<Decimal>()?),
        "0.99999".parse()?
    );
    assert_eq!(cx.erfc(&huge), Decimal::ZERO);
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert_eq!(
        cx.erf(&"1e-500".parse::<Decimal>()?),
        "1.1283e-500".parse()?
    );
    Ok(())
}

/// MPFR endpoints in gaussian.txt resolve these roundings. For saturated
/// erf values the rounded fixture can equal one, so also check a second
/// independently bounded implementation on either side of each switch.
#[cfg(feature = "alloc")]
#[test]
fn word_boundaries() -> Result {
    use numkit::{Context, Decimal, Rounding, Status};
    for p in [7, 16, 17, 34, 35, 70, 71] {
        for mode in [
            Rounding::HalfEven,
            Rounding::HalfDown,
            Rounding::HalfUp,
            Rounding::HalfCeiling,
            Rounding::HalfFloor,
            Rounding::Down,
            Rounding::Up,
            Rounding::Ceiling,
            Rounding::Floor,
            Rounding::ZeroFiveUp,
        ] {
            for text in [
                "-4.01",
                "-0.5",
                "0.00003125",
                "1.75",
                "3.9999999",
                "4",
                "4.0000001",
                "7.9999999",
                "8",
                "15.9999999",
                "16",
                "16.0000001",
                "32",
                "40",
                "64.125",
            ] {
                let x = text.parse::<Decimal>()?;
                let mut cx = Context::new(p)?.with_rounding(mode);
                let mut reference = cx;
                let y = cx.erfc(&x);
                assert_eq!(y, reference.erfc_certified(&x), "erfc({x}) p{p} {mode:?}");
                assert!(cx.status().contains(Status::INEXACT | Status::ROUNDED));
                assert_eq!(
                    cx.erf(&x),
                    reference.erf_certified(&x),
                    "erf({x}) p{p} {mode:?}"
                );
            }
        }
    }
    Ok(())
}
