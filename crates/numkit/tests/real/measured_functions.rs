//! Range tests include stationary points, partial domains and uncertainty.
use numkit::{
    Ball, Bid32, Decimal, Rounding,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn interval(a: &str, b: &str) -> Result<RealSet> {
    Ok(Bounds::new(a.parse()?, b.parse()?)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn reference(name: &str) -> Result<Bounds> {
    for line in include_str!("reference-v1.txt").lines() {
        let mut row = line.split_whitespace();
        if row.next() == Some(name) && row.next() == Some("arb") {
            return Ok(Bounds::new(
                row.next().ok_or("lower")?.parse()?,
                row.next().ok_or("upper")?.parse()?,
            )?);
        }
    }
    Err(name.to_string().into())
}

#[test]
fn sine_maximum_and_tangent_pole() -> Result {
    let ball = Ball::new(Decimal::new(15, 1), Decimal::new(5, 1))?;
    for x in [interval("1", "2")?, RealSet::from(ball)] {
        for p in [8, 24, 70] {
            let s = defined(x.sin_at(p)?)?;
            assert_eq!(s.as_bounds().1, &Decimal::ONE);
            assert!(s.as_bounds().0 > &Decimal::new(84, 2));
            assert!(s.as_bounds().0 < &Decimal::new(85, 2));
            assert!(defined(x.cos_at(p)?)?.contains_zero());
            let SetImage::Partial(PartialRange::Split {
                left_upper,
                right_lower,
            }) = x.tan_at(p)?
            else {
                return Err("expected two tangent branches".into());
            };
            // tan(2) terminates the negative ray. tan(1) starts the positive ray.
            assert!(&left_upper >= reference("tan_two")?.as_bounds().1);
            assert!(&right_lower <= reference("tan_one")?.as_bounds().0);
            assert!(left_upper < Decimal::from(-2) && right_lower > Decimal::new(15, 1));
        }
    }
    let x = interval("-2", "-1")?;
    assert_eq!(defined(x.sin_at(20)?)?.as_bounds().0, &-Decimal::ONE);
    assert!(matches!(
        x.tan_at(20)?,
        SetImage::Partial(PartialRange::Split { .. })
    ));
    Ok(())
}

#[test]
fn narrow_measurements_do_not_acquire_a_pole() -> Result {
    for x in [
        interval("1.5707963", "1.57079632")?,
        RealSet::from(Ball::new(Decimal::new(157079631, 8), Decimal::new(1, 8))?),
    ] {
        assert_eq!(x.tan_at(4), Err(RealError::Unresolved));
        let y = defined(x.tan_at(30)?)?;
        assert!(y.as_bounds().0 > &Decimal::from(30_000_000));
        assert!(y.as_bounds().1 < &Decimal::from(150_000_000));
    }
    let y = defined(interval("1.57079633", "1.57079634")?.tan_at(30)?)?;
    assert!(y.as_bounds().1 < &Decimal::from(-70_000_000));
    Ok(())
}

#[test]
fn long_arcs_and_period_boundaries() -> Result {
    let unit = Bounds::new(-Decimal::ONE, Decimal::ONE)?;
    for x in [
        interval("-2", "2")?,
        interval("1", "5")?,
        interval("-10", "10")?,
    ] {
        assert_eq!(defined(x.sin_at(20)?)?, unit);
        assert_eq!(x.tan_at(20)?, SetImage::Partial(PartialRange::Entire));
    }
    let y = defined(interval("0", "4")?.cos_at(20)?)?;
    assert_eq!(y, unit);
    let y = defined(interval("-2", "2")?.cos_at(20)?)?;
    assert_eq!(y.as_bounds().1, &Decimal::ONE);
    assert!(y.as_bounds().0 > &Decimal::new(-42, 2));
    assert!(matches!(
        interval("0", "3.14159")?.tan_at(20)?,
        SetImage::Partial(PartialRange::Split { .. })
    ));
    assert_eq!(
        interval("0", "3.14160")?.tan_at(20)?,
        SetImage::Partial(PartialRange::Entire)
    );
    let distant = RealSet::from(Ball::new(Decimal::new(1, -100), Decimal::from(2))?);
    assert_eq!(distant.tan_at(8)?, SetImage::Partial(PartialRange::Entire));
    Ok(())
}

#[test]
fn hyperbolic_ranges_include_the_minimum() -> Result {
    let x = interval("-1", "2")?;
    let cosh = defined(x.cosh_at(20)?)?;
    assert_eq!(cosh.as_bounds().0, &Decimal::ONE);
    assert!(cosh.as_bounds().1 > &Decimal::new(376, 2));
    assert!(cosh.as_bounds().1 < &Decimal::new(377, 2));
    let sinh = defined(x.sinh_at(20)?)?;
    assert!(sinh.contains(Decimal::new(-117, 2)));
    assert!(sinh.contains(Decimal::new(362, 2)));
    let tanh = defined(x.tanh_at(20)?)?;
    assert!(tanh.contains(Decimal::new(-76, 2)));
    assert!(tanh.contains(Decimal::new(96, 2)));
    assert!(!tanh.contains(Decimal::ONE));
    assert!(!defined(interval("-2", "-1")?.cosh_at(20)?)?.contains(Decimal::ONE));
    Ok(())
}

#[test]
fn zero_signs_empty_sets_and_limits() -> Result {
    let zero = interval("-0", "0")?;
    for f in [
        RealSet::sin_at,
        RealSet::tan_at,
        RealSet::sinh_at,
        RealSet::tanh_at,
    ] {
        let y = defined(f(&zero, 10)?)?;
        assert!(y.is_singleton() && y.contains_zero());
        assert_eq!(y.try_round_to::<Bid32>(Rounding::HalfEven)?, None);
    }
    for f in [
        RealSet::sin_at,
        RealSet::cos_at,
        RealSet::tan_at,
        RealSet::sinh_at,
        RealSet::cosh_at,
        RealSet::tanh_at,
    ] {
        assert_eq!(f(&RealSet::Empty, 16)?, SetImage::Empty);
        assert_eq!(f(&zero, 0), Err(RealError::Limit));
    }
    let outside = interval("2147483649", "2147483649")?;
    for f in [
        RealSet::sin_at,
        RealSet::cos_at,
        RealSet::tan_at,
        RealSet::sinh_at,
        RealSet::cosh_at,
    ] {
        assert!(matches!(f(&outside, 25)?, SetImage::Defined(_)));
    }
    let expected = Bounds::new(Decimal::new(10_i128.pow(25) - 1, 25), Decimal::ONE)?;
    assert_eq!(defined(outside.tanh_at(25)?)?, expected);
    Ok(())
}

#[test]
fn stationary_points_and_poles_on_a_half_radian_grid() -> Result {
    // In [-5,5] the only nonzero axes are ±π/2, ±π and ±3π/2.
    // Each lies strictly inside a different half-radian cell. These
    // integer comparisons use 3.14 < π < 3.15, independently of the
    // decimal series or derivative estimates.
    for a in -10..=10 {
        for b in a..=10 {
            let contains = |cell| a <= cell && cell < b;
            let max_sin = contains(3) || contains(-10);
            let min_sin = contains(-4) || contains(9);
            let max_cos = a <= 0 && b >= 0;
            let min_cos = contains(-7) || contains(6);
            let half = |n: i32| Decimal::new(i128::from(n) * 5, 1);
            let x = RealSet::from(Bounds::new(half(a), half(b))?);
            for (image, min, max) in [
                (x.sin_at(16)?, min_sin, max_sin),
                (x.cos_at(16)?, min_cos, max_cos),
            ] {
                let y = defined(image)?;
                assert_eq!(y.contains(-Decimal::ONE), min, "{x:?}");
                assert_eq!(y.contains(Decimal::ONE), max, "{x:?}");
            }
            match x.tan_at(16)? {
                SetImage::Defined(_) => assert!(!max_sin && !min_sin),
                SetImage::Partial(PartialRange::Entire) => assert!(b - a >= 7),
                SetImage::Partial(PartialRange::Split { .. }) => {
                    assert!(b - a <= 6 && (max_sin || min_sin));
                }
                other => return Err(format!("{x:?} gave {other:?}").into()),
            }
        }
    }
    Ok(())
}

#[test]
fn inverse_ranges_follow_both_original_endpoints() -> Result {
    let ball = Ball::new(Decimal::new(25, 2), Decimal::new(5, 1))?;
    for x in [interval("-0.25", "0.75")?, RealSet::from(ball)] {
        for p in [1, 8, 40] {
            let range = defined(x.atan_at(p)?)?;
            assert!(range.encloses(reference("atan_small")?));
            assert!(range.encloses(reference("atan_three_quarters")?));
            if p >= 8 {
                assert!(range.as_bounds().0 > &Decimal::new(-25, 2));
                assert!(range.as_bounds().1 < &Decimal::new(65, 2));
            }
        }
    }
    let full = interval("-0.5", "1")?;
    let ball = Ball::new(Decimal::new(75, 2), Decimal::new(125, 2))?;
    for p in [1, 8, 40] {
        let arcsine = defined(full.asin_at(p)?)?;
        let arccosine = defined(full.acos_at(p)?)?;
        assert!(arcsine.encloses(reference("asin_half")?.try_neg()?));
        assert!(arcsine.encloses(reference("asin_one")?));
        assert!(arccosine.encloses(reference("acos_negative_half")?));
        assert_eq!(arccosine.as_bounds().0, &Decimal::ZERO);
        for x in [interval("-0.5", "2")?, RealSet::from(ball.clone())] {
            assert_eq!(
                x.asin_at(p)?,
                SetImage::Partial(PartialRange::Bounded(arcsine.clone()))
            );
            assert_eq!(
                x.acos_at(p)?,
                SetImage::Partial(PartialRange::Bounded(arccosine.clone()))
            );
        }
    }
    Ok(())
}

#[test]
fn inverse_domain_before_rounding() -> Result {
    for op in [RealSet::atan_at, RealSet::asin_at, RealSet::acos_at] {
        assert_eq!(op(&RealSet::Empty, 8)?, SetImage::Empty);
        assert_eq!(op(&RealSet::Empty, 0), Err(RealError::Limit));
    }
    // Outward rounding at one digit would bring all these inputs into
    // contact with a boundary that the original measurement misses.
    for x in [
        interval("1.0001", "2")?,
        interval("-2", "-1.0001")?,
        RealSet::from(Ball::new(Decimal::new(11001, 4), Decimal::new(1, 1))?),
        RealSet::from(Ball::new(Decimal::new(-11001, 4), Decimal::new(1, 1))?),
    ] {
        assert_eq!(x.asin_at(1)?, SetImage::Undefined);
        assert_eq!(x.acos_at(1)?, SetImage::Undefined);
    }
    for x in [
        interval("1", "2")?,
        RealSet::from(Ball::new(Decimal::new(15, 1), Decimal::new(5, 1))?),
    ] {
        let SetImage::Partial(PartialRange::Bounded(y)) = x.asin_at(24)? else {
            return Err("the right boundary belongs to the domain".into());
        };
        assert!(y.encloses(reference("asin_one")?));
        assert_eq!(
            x.acos_at(24)?,
            SetImage::Partial(PartialRange::Bounded(Bounds::singleton(Decimal::ZERO)?))
        );
    }
    let x = interval("-2", "-1")?;
    let SetImage::Partial(PartialRange::Bounded(y)) = x.acos_at(24)? else {
        return Err("the left boundary belongs to the domain".into());
    };
    assert!(y.encloses(reference("pi")?));
    Ok(())
}
