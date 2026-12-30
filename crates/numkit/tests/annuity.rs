//! Ordinary annuities and annuities due checked against individual flows and MPFR.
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
                "pv_due" => cx.present_value_due(&rate, n, &amount),
                "fv_due" => cx.future_value_due(&rate, n, &amount),
                "pay_due" => cx.payment_due(&rate, n, &amount),
                _ => unreachable!(),
            };
            assert_eq!(got, expected, "{line} {mode:?}");
            assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);
            count += 1;
        }
        assert!(fields.next().is_none());
    }
    assert_eq!(count, 300);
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
            let mut pv_due = Rational::ZERO;
            let mut fv_due = Rational::ZERO;
            for t in 1..=n {
                pv += growth.checked_powi(-t)?;
                fv += growth.checked_powi(n - t)?;
                pv_due += growth.checked_powi(1 - t)?;
                fv_due += growth.checked_powi(n + 1 - t)?;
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
                    assert_eq!(
                        cx.present_value_due(&rate, n, &amount),
                        (&a * &pv_due).to_decimal(&mut cx)
                    );
                    assert_eq!(
                        cx.future_value_due(&rate, n, &amount),
                        (&a * &fv_due).to_decimal(&mut cx)
                    );
                    assert_eq!(
                        cx.payment_due(&rate, n, &amount),
                        a.checked_div(&pv_due)?.to_decimal(&mut cx)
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
    // The allocator cannot hold 1 + r.
    let tiny: Decimal = "1e-999999999999999".parse()?;
    assert!(exact.future_value(&tiny, 3, &Decimal::ONE).is_nan());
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

#[test]
fn immediate_first_payment_and_single_rounding() -> Test {
    let mut cx = Context::new(5)?;
    let rate = Decimal::new(5, 3);
    let loan = Decimal::from(1000);
    let arrears = cx.payment(&rate, 6, &loan);
    assert_eq!(
        cx.div(&arrears, &Decimal::new(1005, 3)),
        Decimal::new(16876, 2)
    );
    assert_eq!(cx.payment_due(&rate, 6, &loan), Decimal::new(16875, 2));
    assert_eq!(cx.clear_status(), Status::INEXACT | Status::ROUNDED);

    // With one immediate payment, only the future value earns interest.
    let near_loss = Decimal::new(-9_999_999, 7);
    let one = Decimal::ONE;
    assert_eq!(cx.present_value_due(&near_loss, 1, &one), one);
    assert_eq!(cx.payment_due(&near_loss, 1, &one), one);
    assert_eq!(cx.clear_status(), Status::EMPTY);
    let mut narrow = cx.with_exponents(-2, 2)?;
    let large = Decimal::new(1, -8);
    assert_eq!(
        narrow.future_value_due(&near_loss, 1, &large),
        Decimal::from(10)
    );
    assert!(
        !narrow
            .status()
            .intersects(Status::INEXACT | Status::OVERFLOW)
    );

    let mut exact = Context::UNLIMITED;
    let rate = Decimal::new(25, 2);
    assert_eq!(
        exact.payment_due(&rate, 2, &Decimal::from(180)),
        Decimal::from(100)
    );
    assert_eq!(
        exact.present_value_due(&rate, 2, &Decimal::from(100)),
        Decimal::from(180)
    );
    assert_eq!(
        exact.future_value_due(&rate, 2, &Decimal::from(100)),
        Decimal::new(28125, 2)
    );
    assert_eq!(exact.clear_status(), Status::EMPTY);
    assert!(exact.payment_due(&rate, 2, &one).is_nan());
    assert_eq!(exact.clear_status(), Status::INVALID_OPERATION);
    let tiny: Decimal = "1e-999999999999999".parse()?;
    assert!(exact.present_value_due(&tiny, 3, &one).is_nan());
    assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}

#[test]
fn due_limits_on_both_sides_of_rounding_boundaries() -> Test {
    let tiny = Decimal::new(1, 1_000_000_000);
    let huge = Decimal::new(1, -1_000_000_000);
    let one = Decimal::ONE;
    let half = Decimal::new(5, 1);
    let three = Decimal::from(3);
    let mut cx = Context::new(3)?.with_rounding(Rounding::Floor);
    assert_eq!(cx.present_value_due(&tiny, 2, &one), Decimal::new(199, 2));
    assert_eq!(cx.future_value_due(&-&tiny, 2, &one), Decimal::new(199, 2));
    assert_eq!(cx.payment_due(&-&tiny, 2, &one), Decimal::new(499, 3));
    // At a 50% rate the infinite discounted sum is exactly 3.
    assert_eq!(
        cx.present_value_due(&half, u32::MAX, &one),
        Decimal::new(299, 2)
    );
    assert_eq!(cx.payment_due(&half, u32::MAX, &three), one);
    assert_eq!(
        cx.future_value_due(&-&half, u32::MAX, &one),
        Decimal::new(999, 3)
    );
    assert_eq!(cx.payment_due(&huge, 2, &one), Decimal::new(999, 3));
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);

    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.present_value_due(&-&tiny, 2, &one), Decimal::new(201, 2));
    assert_eq!(cx.future_value_due(&tiny, 2, &one), Decimal::new(201, 2));
    assert_eq!(cx.payment_due(&tiny, 2, &one), Decimal::new(501, 3));
    assert_eq!(
        cx.payment_due(&half, u32::MAX, &three),
        Decimal::new(101, 2)
    );
    assert_eq!(cx.future_value_due(&-&half, u32::MAX, &one), one);
    assert_eq!(
        cx.present_value_due(&huge, u32::MAX, &one),
        Decimal::new(101, 2)
    );
    assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    Ok(())
}

#[test]
fn due_domain_zero_sign_and_range() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let zero = -Decimal::ZERO;
    let one = Decimal::ONE;
    assert!(cx.payment_due(&one, 0, &zero).is_nan());
    assert!(cx.present_value_due(&-Decimal::ONE, 1, &one).is_nan());
    assert!(cx.future_value_due(&zero, 1, &Decimal::INFINITY).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    let snan: Decimal = "-sNaN4".parse()?;
    assert_eq!(cx.payment_due(&Decimal::NAN, 0, &snan).to_string(), "-NaN4");
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);

    for value in [
        cx.present_value_due(&one, 0, &zero),
        cx.future_value_due(&one, 0, &zero),
    ] {
        assert!(value.is_zero() && !value.is_sign_negative());
    }
    for value in [
        cx.payment_due(&one, 2, &zero),
        cx.present_value_due(&one, 2, &zero),
        cx.future_value_due(&one, 2, &zero),
    ] {
        assert!(value.is_zero() && value.is_sign_negative());
    }
    assert_eq!(cx.payment_due(&zero, 2, &one), Decimal::new(5, 1));
    assert_eq!(cx.clear_status(), Status::EMPTY);
    assert_eq!(cx.future_value_due(&one, u32::MAX, &one), Decimal::INFINITY);
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let loss = Decimal::new(-5, 1);
    assert_eq!(cx.payment_due(&loss, u32::MAX, &one), Decimal::ZERO);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn padded_rates_at_exact_discount_boundaries() -> Test {
    // At r = 1/2 the sum of 13 end-of-period discounts is
    // 2(3^13 - 2^13)/3^13. Starting one period earlier multiplies it by 3/2.
    let rate: Decimal = format!("0.5{}", "0".repeat(10_000)).parse()?;
    let denominator = 3i128.pow(13);
    let net = denominator - 2i128.pow(13);
    let cash = Decimal::new(denominator * 5, 1);
    let cash_due = Decimal::from(denominator / 3);
    let principal = Decimal::from(2 * net);
    let principal_due = Decimal::from(net);
    let mut cx = Context::new(7)?;
    assert_eq!(cx.present_value(&rate, 13, &cash), principal_due);
    assert_eq!(cx.present_value_due(&rate, 13, &cash_due), principal_due);
    assert_eq!(
        cx.payment(&rate, 13, &principal),
        Decimal::from(denominator)
    );
    assert_eq!(cx.payment_due(&rate, 13, &principal_due), cash_due);
    assert!(!cx.status().contains(Status::INEXACT));

    // Scaling the cash flow by five moves the present value to the midpoint
    // 7,930,655 at six significant digits.
    let cash = Decimal::new(denominator * 25, 1);
    let mut cx = Context::new(6)?;
    for (mode, expected) in [
        (Rounding::HalfDown, 7_930_650),
        (Rounding::HalfEven, 7_930_660),
        (Rounding::HalfUp, 7_930_660),
    ] {
        cx.rounding = mode;
        assert_eq!(cx.present_value(&rate, 13, &cash), Decimal::from(expected));
        assert_eq!(cx.clear_status(), Status::ROUNDED | Status::INEXACT);
    }
    Ok(())
}
