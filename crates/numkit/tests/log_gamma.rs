//! Independent checks of the signed logarithm of the real gamma function.
#![cfg(test)]
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rounding, Status};

fn decimal(s: &str) -> Decimal {
    s.parse().unwrap()
}

#[test]
fn directed_mpfr() {
    let mut count = 0;
    for row in include_str!("log_gamma.txt").lines() {
        let mut fields = row.split_whitespace();
        let x = decimal(fields.next().unwrap());
        let sign = fields.next().unwrap().parse::<i8>().unwrap();
        let reference = decimal(fields.next().unwrap());
        assert!(fields.next().is_none());
        for p in [7, 34, 100] {
            for mode in [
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
            ] {
                let mut cx = Context::new(p).unwrap().with_rounding(mode);
                let expected = cx.round(&reference);
                cx.clear_status();
                let result = cx.log_gamma(&x);
                assert_eq!(result, (expected, sign), "{x} {p} {mode:?}");
                assert_eq!(cx.status(), Status::INEXACT | Status::ROUNDED);
                count += 1;
            }
        }
    }
    assert_eq!(count, 960);
}

#[test]
fn special_values_and_limits() {
    let mut cx = Context::UNLIMITED;
    for x in ["1.000", "2", "2.0"] {
        assert_eq!(cx.log_gamma(&decimal(x)), (Decimal::ZERO, 1));
    }
    assert_eq!(cx.log_gamma(&Decimal::INFINITY), (Decimal::INFINITY, 1));
    assert_eq!(cx.clear_status(), Status::EMPTY);
    for (x, sign) in [(Decimal::ZERO, 1), (-Decimal::ZERO, -1)] {
        assert_eq!(cx.log_gamma(&x), (Decimal::INFINITY, sign));
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    for x in ["-1", "-123.000", "-1E+900", "-Infinity"] {
        let (v, sign) = cx.log_gamma(&decimal(x));
        assert!(v.is_nan());
        assert_eq!(sign, 0);
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    for (x, flags) in [
        ("-NaN23", Status::EMPTY),
        ("-sNaN23", Status::INVALID_OPERATION),
    ] {
        let (v, sign) = cx.log_gamma(&decimal(x));
        assert_eq!(v.to_string(), "-NaN23");
        assert_eq!(sign, 0);
        assert_eq!(cx.clear_status(), flags);
    }
    // Gamma(-1 - d) is positive and asymptotic to 1/d. The log
    // differs from 99900 ln(10) by O(10^-99900).
    let mut bounded = Context::DEFAULT;
    let x = decimal(&format!("-1.{}1", "0".repeat(99_899)));
    let (v, sign) = bounded.log_gamma(&x);
    assert_eq!(v, decimal("230028.2507901052"));
    assert_eq!(sign, 1);
    assert_eq!(bounded.clear_status(), Status::ROUNDED | Status::INEXACT);

    {
        let mut cx = Context::UNLIMITED;
        let (v, sign) = cx.log_gamma(&decimal("0.5"));
        assert!(v.is_nan());
        assert_eq!(sign, 0);
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
}

#[test]
fn exponent_range_and_traps() {
    let mut cx = Context::new(7).unwrap().with_exponents(-10, 10).unwrap();
    cx.traps = Status::INEXACT;
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.log_gamma(&decimal("0.5"))),
            Err(Status::INEXACT)
        );
    }
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    assert_eq!(cx.log_gamma(&decimal("1e400")), (Decimal::INFINITY, 1));
    assert_eq!(
        cx.clear_status(),
        Status::INEXACT | Status::ROUNDED | Status::OVERFLOW
    );
    let (z, sign) = cx.log_gamma(&decimal("1.00000000000000000000001"));
    assert!(z.is_zero() && z.is_sign_negative());
    assert_eq!(sign, 1);
    assert!(cx.status().contains(Status::UNDERFLOW | Status::SUBNORMAL));
}

#[test]
fn remote_digits() {
    let mut cx = Context::DEFAULT;
    // At this distance the linear terms at 1 and 2 use Euler's constant
    // and one minus Euler's constant. Higher powers cannot change rounding.
    let zeros = "0".repeat(30_000);
    let nines = "9".repeat(30_000);
    for (x, v, sign) in [
        (format!("1.{zeros}1"), "-5.772156649015329e-30002", 1),
        (format!("1.{nines}"), "-4.227843350984671e-30001", 1),
        (format!("-1.{zeros}1"), "69079.85537491436", 1),
        (format!("-0.{nines}"), "69077.55278982137", -1),
        ("-1e-999999999999999".into(), "2302585092994043", -1),
        (
            "1e999999999999999".into(),
            "2.302585092994042e1000000000000014",
            1,
        ),
    ] {
        assert_eq!(cx.log_gamma(&decimal(&x)), (decimal(v), sign));
        assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
    }
}

#[test]
fn log_gamma_at_scratch_underflow() -> Result<(), Box<dyn std::error::Error>> {
    use numkit::{Decimal as D, MAX_EXPONENT as E};
    let mut c = Context::new(6)?;
    let x = D::from_parts(false, 1u8.into(), E - 17)?;
    assert_eq!(c.log_gamma(&x), (D::INFINITY, 1));
    assert!(c.status().contains(Status::OVERFLOW));
    for j in [25, 26, 10000] {
        let x = D::from_parts(true, 1u8.into(), -E - j)?;
        for p in [6, 7] {
            let mut c = Context::new(p)?;
            let (v, s) = c.log_gamma(&x);
            assert_eq!(s, -1);
            assert_eq!(v, -c.ln(&x.abs()));
            assert_eq!(c.status(), Status::ROUNDED | Status::INEXACT);
        }
    }
    Ok(())
}
