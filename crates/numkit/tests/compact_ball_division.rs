//! Exact rational witnesses for compact division and the near-pole fallback.
#![cfg(all(feature = "apd", feature = "apr"))]

use numkit::{
    Ball, CompactBall as B, Context, ConversionError, Decimal as D, MAX_EXPONENT, Rational as Q,
    Rounding, Status,
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn ball(m: &str, r: &str) -> Test<B> {
    Ok(B::new(m.parse()?, r.parse()?)?)
}

fn ends(x: &B) -> Test<[Q; 2]> {
    let a = x.center().to_rational()?;
    let r = x.radius().to_rational()?;
    Ok([&a - &r, a + r])
}

fn check(x: &B, y: &B, z: &B) -> Test {
    assert!(z.radius().precision() <= 18);
    let [lo, hi] = ends(z)?;
    for a in ends(x)? {
        for b in ends(y)? {
            let q = a.checked_div(&b)?;
            assert!(lo <= q && q <= hi, "{x:?} / {y:?} misses {q} in {z:?}");
        }
    }
    Ok(())
}

#[test]
fn exact_corners_across_both_branches() -> Test {
    let one = ball("1", "0")?;
    for p in [1, 3, 18, 70] {
        let mut cx = Context::new(p)?;
        for (b, s) in [
            ("3", "0"),
            ("-3", "1e-90"),
            ("1", "0.099999999999999999"),
            ("1", "0.1"),
            ("-3", "2.8"),
            ("1e-110", "1e-140"),
            ("1e150", "1e-100"),
            ("-31.71", "0.02"),
        ] {
            let y = ball(b, s)?;
            check(&one, &y, &y.recip_direct(&mut cx)?)?;
            for (a, r) in [
                ("0", "0"),
                ("0", "1e120"),
                ("21", "1e-180"),
                ("-2.7", "0.1"),
                ("7.999", "9"),
                ("-3.14", "3.14"),
                ("1e-80", "1e-88"),
            ] {
                let x = ball(a, r)?;
                check(&x, &y, &x.div_direct(&y, &mut cx)?)?;
            }
        }
    }
    Ok(())
}

#[test]
fn directed_radius_division_and_scale_gaps() -> Test {
    let mut up = Context::new(18)?.with_rounding(Rounding::Ceiling);
    let mut exact = Context::UNLIMITED;
    for r in [
        "1",
        "7.12345678901234567",
        "9.99999999999999999",
        "1e-110",
        "1e250",
    ] {
        let x = ball("0", r)?;
        for b in [
            "1",
            "3",
            "7.12345678901234567",
            "9.99999999999999999",
            "1e-410",
            "1e450",
        ] {
            let y = ball(b, "0")?;
            let out = x.div_direct(&y, &mut exact)?;
            assert_eq!(out.radius(), up.div(&x.radius(), y.center()));
            check(&x, &y, &out)?;
        }
    }
    assert_eq!(exact.status(), Status::EMPTY);
    let huge = ball("1e1000000000000", "0")?;
    let tiny = ball("1e-1000000000000", "0")?;
    assert_eq!(huge.recip_direct(&mut exact)?, tiny);
    assert_eq!(huge.div_direct(&huge, &mut exact)?, ball("1", "0")?);
    // A nonzero radius, however distant, subtracts one denominator unit.
    let y = ball("1", "1e-1000000000000")?;
    let out = ball("0", "1")?.div_direct(&y, &mut exact)?;
    assert_eq!(out, ball("0", "1.00000000000000002")?);
    Ok(())
}

#[test]
fn sparse_singleton_over_broad_divisor() -> Test {
    let x = ball("1e1000000000000", "0")?;
    for (b, center) in [("1.5", "7.5e999999999999"), ("-1.5", "-7.5e999999999999")] {
        let y = ball(b, "0.5")?;
        let expected = ball(center, "2.5e999999999999")?;
        let mut cx = Context::UNLIMITED;
        assert_eq!(x.div_direct(&y, &mut cx), Ok(expected.clone()));
        let full = Ball::from(x.clone()).div_direct(&Ball::from(y), &mut cx)?;
        assert_eq!(full, Ball::from(expected));
        assert_eq!(cx.status(), Status::EMPTY);
    }
    Ok(())
}

#[test]
fn denominator_prefix_rounds_down() -> Test {
    let x = ball("0", "1")?;
    for digits in [17, 18, 19, 37, 38, 39, 40, 57, 58, 124, 1024] {
        let tail = "9".repeat(digits);
        let y = ball(&format!("1.{tail}"), "0.000000000000000001")?;
        let mut cx = Context::new(80)?;
        let out = x.div_direct(&y, &mut cx)?;
        check(&x, &y, &out)?;
        let full = Ball::from(x.clone()).div_direct(&Ball::from(y.clone()), &mut cx)?;
        assert!(out.radius() >= *full.radius());
        assert!(out.radius() <= full.radius() + &D::new(2, 17));
    }
    Ok(())
}

#[test]
fn recenter_near_the_pole_including_long_cancellation() -> Test {
    for zeros in [3, 26, 99, 500] {
        for sign in ["", "-"] {
            let y = ball(&format!("{sign}1.{}1", "0".repeat(zeros)), "1")?;
            let full_y = Ball::from(y.clone());
            for x in [ball("1", "0")?, ball("-1", "0.01")?, ball("0.1", "1")?] {
                let mut cx = Context::new(60)?
                    .with_rounding(Rounding::Floor)
                    .with_traps(Status::INEXACT);
                let mut reference = cx;
                let out = x.div_direct(&y, &mut cx)?;
                let full = Ball::from(x.clone()).div_direct(&full_y, &mut reference)?;
                assert_eq!(cx.status(), reference.status());
                assert_eq!(cx.rounding, Rounding::Floor);
                assert_eq!(cx.traps, Status::INEXACT);
                assert_eq!(out, B::try_from(full.clone())?);
                assert!(Ball::from(out.clone()).contains_ball(&full));
                check(&x, &y, &out)?;
            }
            let mut cx = Context::new(60)?;
            assert_eq!(
                y.recip_direct(&mut cx)?,
                B::try_from(full_y.recip_direct(&mut cx)?)?
            );
        }
    }
    Ok(())
}

#[test]
fn tight_vs_full_on_thin_exact_centers() -> Test {
    let x = ball("7", "1e-120")?;
    let y = ball("-2", "1e-100")?;
    let mut cx = Context::new(60)?;
    let out = x.div_direct(&y, &mut cx)?;
    let full = Ball::from(x.clone()).div_direct(&Ball::from(y.clone()), &mut cx)?;
    check(&x, &y, &out)?;
    assert_eq!(out.center(), full.center());
    assert!(out.radius() >= *full.radius());
    assert!(out.radius() <= full.radius() * &"1.0000000000000001".parse::<D>()?);
    Ok(())
}

#[test]
fn center_flags_traps_and_subnormal_rounding() -> Test {
    let mut cx = Context::new(3)?
        .with_exponents(-2, 2)?
        .with_rounding(Rounding::Floor)
        .with_traps(Status::INEXACT);
    let x = ball("2.51", "0")?;
    let two = ball("2", "0")?;
    assert_eq!(x.div_direct(&two, &mut cx)?, ball("1.26", "0.005")?);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    // Stale inexact must not add a second center allowance.
    assert_eq!(two.recip_direct(&mut cx)?, ball("0.5", "0")?);
    assert_eq!(cx.rounding, Rounding::Floor);
    assert_eq!(cx.traps, Status::INEXACT);
    cx.clear_status();
    let x = ball("0.00001", "1e-90")?;
    let y = ball("2", "1e-50")?;
    let small = x.div_direct(&y, &mut cx)?;
    assert!(small.center().is_zero());
    assert!(small.radius() > D::new(1, 4));
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    check(&x, &y, &small)?;
    let huge = ball("0", "1e450")?;
    assert_eq!(huge.div_direct(&two, &mut cx)?, ball("0", "5e449")?);
    assert_eq!(cx.status(), Status::EMPTY);
    assert_eq!(
        ball("0.0001", "0")?.recip_direct(&mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::OVERFLOW));
    let mut exact = Context::UNLIMITED;
    assert!(ball("3", "0")?.recip_direct(&mut exact).is_err());
    Ok(())
}

#[test]
fn storage_floor_and_range_errors() -> Test {
    let limit = MAX_EXPONENT + Context::MAX_PRECISION as i64;
    let raw = |c: u128, e| D::from_parts(false, c.into(), e);
    let mut cx = Context::new(20)?;
    let floor = raw(1, -limit)?;
    let tiny = B::new(D::ZERO, floor.clone())?;
    let huge = B::new(raw(1, limit)?, D::ZERO)?;
    assert_eq!(tiny.div_direct(&huge, &mut cx)?.radius(), floor);
    let y = B::new(raw(10000, -limit)?, floor.clone())?;
    let r = tiny.div_direct(&y, &mut cx)?;
    let mut up = Context::new(18)?.with_rounding(Rounding::Ceiling);
    assert_eq!(r.radius(), up.div(&D::ONE, &D::from(9999)));
    let numerator = B::new(D::ZERO, raw(1, limit)?)?;
    let divisor = B::new(floor, D::ZERO)?;
    assert_eq!(
        numerator.div_direct(&divisor, &mut cx),
        Err(ConversionError::Range)
    );
    Ok(())
}

#[test]
fn distinguish_zero_from_lost_clearance() -> Test {
    let mut cx = Context::new(3)?;
    for y in [
        ball("0", "0")?,
        ball("0", "1")?,
        ball("-1", "1")?,
        ball("1", "2")?,
    ] {
        assert_eq!(
            y.recip_direct(&mut cx),
            Err(ConversionError::DivisionByZero)
        );
        assert_eq!(cx.clear_status(), Status::DIVISION_BY_ZERO);
    }
    let e = -MAX_EXPONENT - 20;
    let raw = |c: u128| D::from_parts(false, c.into(), e);
    let y = B::new(raw(10u128.pow(20) + 1)?, raw(10u128.pow(20))?)?;
    let x = B::new(raw(1)?, D::ZERO)?;
    assert_eq!(x.div_direct(&y, &mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(!cx.status().contains(Status::DIVISION_BY_ZERO));
    assert!(x.div_direct(&y, &mut Context::new(32)?)?.contains(&D::ONE));
    Ok(())
}
