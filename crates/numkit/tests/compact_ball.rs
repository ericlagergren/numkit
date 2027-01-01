//! Exact witnesses and tightness checks for fixed-size decimal radii.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    Ball, CompactBall, Context, ConversionError, Decimal, MAX_EXPONENT, Rational, Rounding, Status,
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn ball(center: &str, radius: &str) -> Test<CompactBall> {
    Ok(CompactBall::new(center.parse()?, radius.parse()?)?)
}

fn bounds(x: &CompactBall) -> Test<[Rational; 2]> {
    let m = x.center().to_rational()?;
    let r = x.radius().to_rational()?;
    Ok([&m - &r, m + r])
}

#[track_caller]
fn check([lo, hi]: &[Rational; 2], value: Rational) {
    assert!(lo <= &value && &value <= hi, "{value} outside [{lo}, {hi}]");
}

#[test]
fn independent_rational_corners() -> Test {
    let inputs = [
        ball("0", "0")?,
        ball("-1.255", "0")?,
        ball("0.23", "0.9")?,
        ball("2", "2")?,
        ball("1e-30", "1e-50")?,
        ball("-1e60", "2e-60")?,
        ball(
            &format!("-0.{}", "71".repeat(58)),
            &format!("0.{}", "12".repeat(55)),
        )?,
    ];
    let z = ball("-9.99", "0.007")?;
    let zs = bounds(&z)?;
    for p in [1, 3, 18, 70] {
        let mut cx = Context::new(p)?.with_rounding(Rounding::Down);
        for a in &inputs {
            let xs = bounds(a)?;
            for b in &inputs {
                let ys = bounds(b)?;
                let sum = bounds(&a.add_direct(b, &mut cx)?)?;
                let difference = bounds(&a.sub_direct(b, &mut cx)?)?;
                let product = bounds(&a.mul_direct(b, &mut cx)?)?;
                let fused = bounds(&a.fma_direct(b, &z, &mut cx)?)?;
                for x in &xs {
                    for y in &ys {
                        check(&sum, x + y);
                        check(&difference, x - y);
                        check(&product, x * y);
                        for w in &zs {
                            check(&fused, x * y + w);
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn construction_and_conversion() -> Test {
    assert!(size_of::<CompactBall>() < size_of::<Ball<Decimal>>());
    for (x, r) in [("NaN", "0"), ("1", "Infinity"), ("-Infinity", "-1")] {
        assert_eq!(
            CompactBall::new(x.parse()?, r.parse()?),
            Err(ConversionError::NonFinite)
        );
    }
    assert_eq!(
        CompactBall::new(Decimal::ZERO, -Decimal::ONE),
        Err(ConversionError::Invalid)
    );
    let point = ball("-0", "-0")?;
    assert!(point.center().is_sign_negative());
    assert_eq!(point.radius(), Decimal::ZERO);
    assert!(!point.contains(&Decimal::NAN));
    let inclusive = ball("-1", "0.5")?;
    assert!(inclusive.contains(&"-1.5".parse()?));
    assert!(inclusive.contains(&"-0.5".parse()?));
    assert!(!inclusive.contains(&"-0.4999999999999999999999999999".parse()?));

    for width in [1, 17, 18, 19, 38, 39, 40, 57, 58, 1000, 10001] {
        for digit in ["1", "9", "0"] {
            let text = format!("1.{}", digit.repeat(width));
            let full = Ball::new(Decimal::from(-9), text.parse::<Decimal>()?)?;
            let stored = CompactBall::try_from(full.clone())?;
            let upper = stored.radius();
            assert!(upper.precision() <= 18);
            assert!(upper >= *full.radius());
            let mut ceiling = Context::new(18)?.with_rounding(Rounding::Ceiling);
            let tight = ceiling.round(full.radius());
            // An unseen tail of all zeros may cost one extra compact unit.
            assert!(upper <= &tight + &Decimal::new(1, 17));
            let expanded = Ball::from(stored.clone());
            assert!(expanded.contains_ball(&full));
            assert_eq!(CompactBall::try_from(expanded)?, stored);
        }
    }
    Ok(())
}

#[test]
fn radius_sums_and_products_agree_with_directed_rounding() -> Test {
    let mut ceiling = Context::new(18)?.with_rounding(Rounding::Ceiling);
    let mut cx = Context::UNLIMITED;
    for a in [
        "0",
        "1",
        "1.00000000000000001",
        "9.99999999999999999",
        "7.1671",
    ] {
        let x = ball("0", a)?;
        for gap in [-450, -19, -18, -17, -1, 0, 1, 17, 18, 19, 450] {
            for b in ["0", "1", "5.00000000000000009", "9.99999999999999999"] {
                let y = ball("0", &format!("{b}e{gap}"))?;
                let sum = ceiling.add(&x.radius(), &y.radius());
                let product = ceiling.mul(&x.radius(), &y.radius());
                assert_eq!(x.add_direct(&y, &mut cx)?.radius(), sum);
                assert_eq!(x.mul_direct(&y, &mut cx)?.radius(), product);
            }
        }
    }
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn raw_exponent_edges_and_wide_gaps() -> Test {
    let mut cx = Context::new(8)?;
    let limit = MAX_EXPONENT + Context::MAX_PRECISION as i64;
    let quantum = Decimal::from_parts(false, 1u8.into(), -limit)?;
    let tiny = CompactBall::new(Decimal::ZERO, quantum.clone())?;
    assert_eq!(tiny.mul_direct(&tiny, &mut cx)?.radius(), quantum);
    let unit = ball("0", "1")?;
    assert_eq!(
        unit.add_direct(&tiny, &mut cx)?,
        ball("0", "1.00000000000000001")?
    );
    let large = Decimal::from_parts(false, 999_999_999_999_999_999u64.into(), limit)?;
    let huge = CompactBall::new(Decimal::ZERO, large.clone())?;
    assert_eq!(huge.radius(), large);
    assert_eq!(huge.add_direct(&tiny, &mut cx), Err(ConversionError::Range));
    assert_eq!(huge.mul_direct(&huge, &mut cx), Err(ConversionError::Range));
    assert_eq!(
        huge.mul_direct(&tiny, &mut cx)?,
        ball("0", "999999999999999999")?
    );
    let over = Decimal::from_parts(false, 1_000_000_000_000_000_000u64.into(), limit)?;
    assert_eq!(
        CompactBall::new(Decimal::ZERO, over),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn center_flags_cancellation_and_separate_exponent_limits() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    let a = ball("999", "0")?;
    let two = ball("2", "0")?;
    let z = ball("-1997", "0")?;
    assert_eq!(a.fma_direct(&two, &z, &mut cx)?, ball("1", "0")?);
    assert_eq!(a.mul_direct(&two, &mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let one = ball("1", "0")?;
    let tie = ball("1.255", "0")?.mul_direct(&one, &mut cx)?;
    assert_eq!(tie, ball("1.26", "0.005")?);
    assert!(tie.contains(&"1.255".parse()?));
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert_eq!(one.mul_direct(&one, &mut cx)?, one);
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.traps, Status::INEXACT);
    let tiny = ball("1e-4", "0")?.mul_direct(&ball("0.1", "0")?, &mut cx)?;
    assert_eq!(tiny, ball("0", "1e-4")?);
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let wide = ball("0", "1e450")?;
    assert_eq!(wide.mul_direct(&two, &mut cx)?, ball("0", "2e450")?);
    let narrow = ball("0", "1e-410")?;
    assert_eq!(narrow.mul_direct(&narrow, &mut cx)?, ball("0", "1e-820")?);
    assert_eq!(cx.status(), Status::EMPTY);
    Ok(())
}

#[test]
fn product_cut_at_decade_and_exponent_boundaries() -> Test {
    // Exercise both sides of 10^35, an exact cut, one discarded unit,
    // and the maximum 36-digit product. Compare with a single ceiling.
    let mut ceiling = Context::new(18)?.with_rounding(Rounding::Ceiling);
    let mut cx = Context::UNLIMITED;
    for a in ["1", "1.00000000000000001", "2", "9.99999999999999999"] {
        for b in [
            "4.99999999999999999",
            "5",
            "5.00000000000000001",
            "9.99999999999999999",
        ] {
            let x = ball("0", a)?;
            let y = ball("0", b)?;
            let exact = &x.radius() * &y.radius();
            assert_eq!(x.mul_direct(&y, &mut cx)?.radius(), ceiling.round(&exact));
        }
    }

    // With a full significand at the floor, the raw product may need
    // more than 17 discarded digits even when it has 35 digits.
    let limit = MAX_EXPONENT + Context::MAX_PRECISION as i64;
    let floor = |c: u64| Decimal::from_parts(false, c.into(), -limit);
    let x = CompactBall::new(Decimal::ZERO, floor(100_000_000_000_000_001)?)?;
    for (factor, expected) in [
        ("1", 100_000_000_000_000_001),
        ("0.1", 10_000_000_000_000_001),
        ("1e-17", 2),
        ("1e-18", 1),
    ] {
        assert_eq!(
            x.mul_direct(&ball("0", factor)?, &mut cx)?.radius(),
            floor(expected)?
        );
    }
    Ok(())
}
