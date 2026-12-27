//! End-of-period annuities checked against individual flows and MPFR.
#![cfg(feature = "alloc")]

use numkit::{Context, Decimal, Rational, Rounding, Status};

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
fn independent_directed_powers() -> Test {
    let mut count = 0;
    for line in include_str!("annuity.txt").lines() {
        let mut fields = line.split_whitespace();
        let mut cx = Context::new(fields.next().unwrap().parse()?)?;
        let rate: Decimal = fields.next().unwrap().parse()?;
        let n = fields.next().unwrap().parse()?;
        let amount: Decimal = fields.next().unwrap().parse()?;
        let kind = fields.next().unwrap();
        for mode in MODES {
            cx.rounding = mode;
            let expected: Decimal = fields.next().unwrap().parse()?;
            let got = match kind {
                "fv" => cx.future_value(&rate, n, &amount),
                "pv" => cx.present_value(&rate, n, &amount),
                "pay" => cx.payment(&rate, n, &amount),
                _ => unreachable!(),
            };
            assert_eq!(got, expected, "{line} {mode:?}");
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 150);
    Ok(())
}

#[test]
fn independent_cash_flows() -> Test {
    for text in ["-0.9999", "-0.12", "0", "0.005", "0.25", "2"] {
        let rate: Decimal = text.parse()?;
        let growth = Rational::ONE + rate.to_rational()?;
        for n in [1, 2, 6, 13] {
            let mut pv = Rational::ZERO;
            let mut fv = Rational::ZERO;
            for t in 1..=n {
                pv += growth.checked_powi(-t)?;
                fv += growth.checked_powi(n - t)?;
            }
            let n = n as u32;
            for cash in [-125, 1000] {
                let amount = Decimal::from(cash);
                let a = amount.to_rational()?;
                for mode in MODES {
                    let mut cx = Context::new(9)?.with_rounding(mode);
                    assert_eq!(
                        cx.present_value(&rate, n, &amount),
                        (&a * &pv).to_decimal(&mut cx)
                    );
                    assert_eq!(
                        cx.future_value(&rate, n, &amount),
                        (&a * &fv).to_decimal(&mut cx)
                    );
                    assert_eq!(
                        cx.payment(&rate, n, &amount),
                        a.checked_div(&pv)?.to_decimal(&mut cx)
                    );
                }
            }
        }
    }
    Ok(())
}

#[test]
fn domains_clamp_and_exactness() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-2, 2)?.with_clamp(true);
    for rate in [-Decimal::ONE, Decimal::from(-2), Decimal::INFINITY] {
        assert!(cx.payment(&rate, 1, &Decimal::ZERO).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    }
    assert!(cx.payment(&Decimal::ZERO, 0, &Decimal::ONE).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let z = cx.future_value(&Decimal::ONE, 0, &-Decimal::ONE);
    assert!(z.is_zero() && !z.is_sign_negative());
    assert_eq!(z.exponent(), -1);
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let z = cx.present_value(&Decimal::ONE, 10, &-Decimal::ZERO);
    assert!(z.is_zero() && z.is_sign_negative());
    assert_eq!(cx.clear_status(), Status::CLAMPED);
    let signal: Decimal = "-sNaN3".parse()?;
    assert_eq!(cx.payment(&Decimal::NAN, 2, &signal).to_string(), "-NaN3");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let r = Decimal::new(-9_999_999, 7);
    assert_eq!(cx.payment(&r, 1, &Decimal::new(1, -8)), Decimal::from(10));
    assert_eq!(
        cx.present_value(&r, 1, &Decimal::new(1, 6)),
        Decimal::from(10)
    );
    assert!(
        !cx.status()
            .intersects(Status::INEXACT | Status::OVERFLOW | Status::UNDERFLOW)
    );

    let mut exact = Context::UNLIMITED;
    assert_eq!(
        exact.present_value(&Decimal::ONE, 2, &Decimal::from(4)),
        Decimal::from(3)
    );
    assert!(exact.payment(&Decimal::ZERO, 3, &Decimal::ONE).is_nan());
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    assert!(
        exact
            .future_value(&Decimal::ONE, u32::MAX, &Decimal::ONE)
            .is_nan()
    );
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn near_zero_and_discount_limits() -> Test {
    let tiny = Decimal::new(1, 1_000_000_000);
    let one = Decimal::ONE;
    let two = Decimal::from(2);
    let half = Decimal::new(5, 1);
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    assert_eq!(cx.present_value(&tiny, 2, &one), Decimal::new(199, 2));
    assert_eq!(cx.future_value(&tiny, 2, &one), two);
    assert_eq!(cx.payment(&tiny, 2, &one), half);
    assert_eq!(cx.payment(&-&tiny, 2, &one), Decimal::new(499, 3));
    assert_eq!(
        cx.present_value(&half, u32::MAX, &one),
        Decimal::new(199, 2)
    );
    assert_eq!(
        cx.future_value(&-&half, u32::MAX, &one),
        Decimal::new(199, 2)
    );
    assert_eq!(cx.payment(&half, u32::MAX, &one), half);
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.present_value(&tiny, 2, &one), two);
    assert_eq!(cx.future_value(&tiny, 2, &one), Decimal::new(201, 2));
    assert_eq!(cx.payment(&tiny, 2, &one), Decimal::new(501, 3));
    assert_eq!(cx.payment(&half, u32::MAX, &one), Decimal::new(501, 3));
    assert_eq!(
        cx.present_value(&half, u32::MAX, &-one),
        Decimal::new(-199, 2)
    );
    assert_eq!(cx.status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn range_and_repeated_traps() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let half = Decimal::new(5, 1);
    assert_eq!(cx.payment(&-&half, u32::MAX, &Decimal::ONE), Decimal::ZERO);
    assert_eq!(
        cx.clear_status(),
        Status::SUBNORMAL | Status::UNDERFLOW | Status::CLAMPED | Status::INEXACT | Status::ROUNDED
    );
    assert_eq!(
        cx.present_value(&-&half, u32::MAX, &-Decimal::ONE),
        -Decimal::INFINITY
    );
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let huge: Decimal = "1e999999999999999999".parse()?;
    cx.traps = Status::OVERFLOW;
    for _ in 0..2 {
        assert_eq!(
            cx.checked(|c| c.future_value(&huge, u32::MAX, &Decimal::ONE)),
            Err(Status::OVERFLOW)
        );
    }
    Ok(())
}
