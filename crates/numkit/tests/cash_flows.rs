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
    // Rounded NPV evaluates huge rates without dense alignment.
    assert_eq!(cx.npv(&huge, &flows), -Decimal::ONE);
    assert!(cx.clear_status().contains(Status::INEXACT));
    let mut ceil_cx = Context::new(3)?.with_rounding(Rounding::Ceiling);
    assert_eq!(ceil_cx.npv(&huge, &flows), "-0.999".parse()?);
    // Exact IRR alignment still rejects absurdly huge exponents that fail fits().
    let absurd: Decimal = "1e100000000000000".parse()?;
    assert_eq!(
        Decimal::irr(&flows, Decimal::ZERO, absurd, 1),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn npv_past_old_limits() -> Test {
    // Alignment past 100,000 digits: tiny positive/negative and huge rates.
    let flows = [-1000, 1000].map(Decimal::from);
    for (r, floor_exp, ceil_exp) in [
        ("1e-100001", "-1e-99998", "-0.9999e-99998"),
        ("-1e-100001", "1.000e-99998", "1.001e-99998"),
    ] {
        let rate: Decimal = r.parse()?;
        let mut fl = Context::new(4)?.with_rounding(Rounding::Floor);
        assert_eq!(fl.npv(&rate, &flows), floor_exp.parse()?, "floor {r}");
        assert!(fl.clear_status().contains(Status::INEXACT));
        let mut ce = Context::new(4)?.with_rounding(Rounding::Ceiling);
        assert_eq!(ce.npv(&rate, &flows), ceil_exp.parse()?, "ceil {r}");
        assert!(ce.clear_status().contains(Status::INEXACT));
    }

    // Cancellation near -1 past 100,000 digits: -1 + 1e-100001.
    let mut exact = Context::UNLIMITED;
    let near = exact.sub(&"1e-100001".parse::<Decimal>()?, &Decimal::ONE);
    let mut cx = Context::new(6)?;
    assert_eq!(
        cx.npv(&near, &[Decimal::from(1), Decimal::from(2)]),
        "2e100001".parse()?
    );
    assert!(cx.clear_status().contains(Status::INEXACT));

    // Denominator power digits past 100,000: 60,000 level payments at 10%
    // (60,000 * 2 = 120,000 > 100,000), compared against 10 * (1 - 1.1^-60000).
    let mut level = vec![Decimal::ONE; 60_001];
    level[0] = Decimal::ZERO;
    let mut fl = Context::new(20)?.with_rounding(Rounding::Floor);
    let mut ce = Context::new(20)?.with_rounding(Rounding::Ceiling);
    assert_eq!(
        fl.npv(&Decimal::new(1, 1), &level),
        "9.9999999999999999999".parse()?
    );
    assert!(fl.clear_status().contains(Status::INEXACT));
    assert_eq!(ce.npv(&Decimal::new(1, 1), &level), Decimal::from(10));
    assert!(ce.clear_status().contains(Status::INEXACT));

    // 2,000 level payments of 10 at 1% with wide 55-digit rate (2000 * 56 > 100,000),
    // compared against -1000 + 10 * (1 - 1.01^-2000) / 0.01.
    let mut wide_flows = vec![Decimal::from(10); 2_001];
    wide_flows[0] = Decimal::from(-1000);
    let rate_exact = Decimal::new(1, 2);
    let rate_padded: Decimal =
        "0.01000000000000000000000000000000000000000000000000000001".parse()?;
    let mut cx = Context::new(20)?;
    let exact_ref: Decimal = "-0.0000022764202210400851376".parse()?;
    assert_eq!(cx.npv(&rate_exact, &wide_flows), cx.round(&exact_ref));
    let mut padded_cx = Context::new(6)?;
    let got_padded = padded_cx.npv(&rate_padded, &wide_flows);
    assert_eq!(got_padded, "-0.00000227642".parse()?);

    // Destination precision past 100,000 digits: 1 / (1 + 2) = 1/3.
    let mut wide = Context::new(100_001)?;
    let third = wide.npv(&Decimal::from(2), &[Decimal::ZERO, Decimal::ONE]);
    assert!(wide.status().contains(Status::INEXACT));
    let text = third.to_string();
    assert_eq!(text.len(), 100_003); // "0." + 100,001 digits
    assert!(text.starts_with("0.333333333333"));
    assert!(text.ends_with("333333"));

    // Exact midpoint with periods = 100_002 (exp_digits = 200_004 > initial 100_000 budget):
    // 1.005 + 0 + ... + 1 * 1.05^-100001 - 1.05 * 1.05^-100002 == 1.005 exact.
    let mut mid_flows = vec![Decimal::ZERO; 100_003];
    mid_flows[0] = Decimal::new(1005, 3);
    mid_flows[100_001] = Decimal::ONE;
    mid_flows[100_002] = Decimal::new(-105, 2);
    let r05 = Decimal::new(5, 2);
    let mut he = Context::new(3)?.with_rounding(Rounding::HalfEven);
    assert_eq!(he.npv(&r05, &mid_flows), Decimal::ONE);
    assert!(he.clear_status().contains(Status::INEXACT));
    let mut hu = Context::new(3)?.with_rounding(Rounding::HalfUp);
    assert_eq!(hu.npv(&r05, &mid_flows), Decimal::new(101, 2));
    assert!(hu.clear_status().contains(Status::INEXACT));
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
