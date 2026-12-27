//! Discounted cash flows against independently summed exact fractions.
#![cfg(feature = "alloc")]

use numkit::{Context, ConversionError, Decimal, Rational, RootStop, Rounding, Status};
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn discount_each_payment_independently() -> Test {
    let flows = [-1000, 175, 175, 175, 175, 175, 142].map(Decimal::from);
    for r in ["0", "0.005", "-0.01", "-0.999999", "1e-100", "9"] {
        let r: Decimal = r.parse()?;
        let growth = Rational::ONE + r.to_rational()?;
        let mut sum = Rational::ZERO;
        for (t, amount) in flows.iter().enumerate() {
            sum += amount
                .to_rational()?
                .checked_div(&growth.checked_powi(t as i32)?)?;
        }
        for rounding in [
            Rounding::Floor,
            Rounding::Ceiling,
            Rounding::HalfEven,
            Rounding::ZeroFiveUp,
        ] {
            let mut cx = Context::new(14)?.with_rounding(rounding);
            let expected = sum.to_decimal(&mut cx);
            let flags = cx.clear_status();
            assert_eq!(cx.npv(&r, &flows), expected);
            assert_eq!(cx.status() & Status::INEXACT, flags & Status::INEXACT);
        }
    }
    Ok(())
}

#[test]
fn cancellation_and_tiny_rates() -> Test {
    let mut cx = Context::new(5)?;
    let scale: Decimal = "1e100".parse()?;
    let flows = [-scale.clone(), scale];
    let tiny = "1e-100".parse::<Decimal>()?;
    assert_eq!(cx.npv(&tiny, &flows), -Decimal::ONE);
    assert!(cx.clear_status().contains(Status::INEXACT));
    cx.rounding = Rounding::Ceiling;
    assert_eq!(cx.npv(&tiny, &flows), "-0.99999".parse()?);
    let exact = [Decimal::from(-100), Decimal::from(110)];
    assert!(cx.npv(&Decimal::new(1, 1), &exact).is_zero());
    let mut exact_cx = Context::UNLIMITED;
    assert_eq!(
        exact_cx.npv(&Decimal::ONE, &[-1, 3].map(Decimal::from)),
        Decimal::new(5, 1)
    );
    assert!(
        exact_cx
            .npv(&Decimal::from(2), &[0, 1].map(Decimal::from))
            .is_nan()
    );
    assert_eq!(exact_cx.status(), Status::INVALID_OPERATION);
    Ok(())
}

#[test]
fn multiple_returns_preserve_brackets() -> Test {
    // −100q² + 230q − 132 = −100(q−1.1)(q−1.2).
    let flows = [-100, 230, -132].map(Decimal::from);
    let cent = |r| Decimal::new(r, 2);
    for (a, b, root) in [(0, 15, 10), (15, 30, 20)] {
        for n in [0, 1, 10, 48] {
            let bracket = Decimal::irr(&flows, cent(a), cent(b), n)?;
            assert_eq!((bracket.iterations, bracket.stop), (n, RootStop::Limit));
            assert!(bracket.lower < cent(root) && cent(root) < bracket.upper);
        }
    }
    assert_eq!(
        Decimal::irr(&flows, cent(0), cent(30), 5),
        Err(ConversionError::Invalid)
    );
    let exact = Decimal::irr(&flows, cent(10), cent(30), 5)?;
    assert_eq!(
        (exact.lower, exact.stop, exact.iterations),
        (cent(10), RootStop::Exact, 0)
    );
    let loss = Decimal::irr(&[-100, 50].map(Decimal::from), cent(-90), cent(-10), 1)?;
    assert_eq!((loss.lower, loss.stop), (cent(-50), RootStop::Exact));
    Ok(())
}

#[test]
fn errors_limits_and_traps() -> Test {
    let mut cx = Context::new(3)?;
    let flows = [-1, 1].map(Decimal::from);
    for invalid in [-Decimal::ONE, Decimal::from(-2), Decimal::INFINITY] {
        assert!(cx.npv(&invalid, &flows).is_nan());
        assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
        assert!(Decimal::irr(&flows, invalid, Decimal::ONE, 1).is_err());
    }
    assert!(cx.npv(&Decimal::ZERO, &[]).is_nan());
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    assert_eq!(
        Decimal::irr(
            &[Decimal::ZERO, Decimal::ZERO],
            Decimal::ZERO,
            Decimal::ONE,
            1
        ),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        cx.npv(&Decimal::NAN, &["sNaN12".parse()?]).to_string(),
        "NaN12"
    );
    assert_eq!(cx.clear_status(), Status::INVALID_OPERATION);
    cx.traps = Status::INSUFFICIENT_STORAGE;
    let huge: Decimal = "1e10000000000".parse()?;
    assert_eq!(
        cx.checked(|c| c.npv(&huge, &flows)),
        Err(Status::INSUFFICIENT_STORAGE)
    );
    assert_eq!(
        Decimal::irr(&flows, Decimal::ZERO, huge, 1),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn immediate_payment_and_reversed_bracket() -> Test {
    let mut cx = Context::new(3)?;
    let due = Decimal::new(12345, 2);
    let huge: Decimal = "1e10000000000".parse()?;
    assert_eq!(
        cx.npv(&huge, core::slice::from_ref(&due)),
        Decimal::from(123)
    );
    assert!(cx.npv(&-Decimal::ONE, &[due]).is_nan());
    assert_eq!(
        Decimal::irr(
            &[-100, 110].map(Decimal::from),
            Decimal::ONE,
            Decimal::ZERO,
            4
        ),
        Err(ConversionError::Invalid)
    );
    Ok(())
}
