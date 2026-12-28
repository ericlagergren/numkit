//! Signed real gamma on and between nonpositive integer poles.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected finite domain, got {other:?}").into()),
    }
}

fn pair(a: D, b: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let sum = exact.add(&a, &b);
    let span = exact.sub(&b, &a);
    let c = exact.div(&sum, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([Bounds::new(a, b)?.into(), Ball::new(c, r)?.into()])
}

fn split(upper: &str, lower: &str) -> Result<SetImage> {
    Ok(SetImage::Partial(PartialRange::Split {
        left_upper: upper.parse()?,
        right_lower: lower.parse()?,
    }))
}

#[test]
fn every_whole_strip_against_arb() -> Result {
    let mut count = 0;
    for (index, line) in include_str!("gamma_strips.txt").lines().enumerate() {
        let n = i32::try_from(index)? + 1;
        let p = if n == 64 { 80 } else { 14 };
        let (a, b) = line.split_once(' ').ok_or("missing gamma value")?;
        let y = Bounds::new(a.parse()?, b.parse()?)?.round_with(&mut Context::new(p)?)?;
        let ray = if n % 2 == 0 {
            PartialRange::AtLeast(y.into_bounds().0)
        } else {
            PartialRange::AtMost(y.into_bounds().1)
        };
        let x = RealSet::from(Bounds::new(D::from(-n), D::from(1 - n))?);
        assert_eq!(x.gamma_real_at(p)?, SetImage::Partial(ray), "n={n}");
        count += 1;
    }
    assert_eq!(count, 64);
    Ok(())
}

#[test]
fn both_outer_strips_and_multi_pole_dominance() -> Result {
    for (a, b, upper, lower) in [
        ("-1.1", "-0.9", "-10.57056", "9.714806"),
        ("-1.9", "-0.1", "-3.544643", "2.302407"),
        ("-0.1", "2", "-10.68628", "0.8856031"),
        // The tiny first segment lies near −4. The third strip
        // determines the negative bound even with later poles.
        ("-4.0001", "0", "-0.8881363", "0.2451275"),
        ("-64", "2", "-6.178353e-87", "9.684857e-89"),
    ] {
        for x in pair(a.parse()?, b.parse()?)? {
            assert_eq!(x.gamma_real_at(7)?, split(upper, lower)?, "a={a}");
        }
    }
    for (a, b, upper) in [
        ("-1", "-0.9", "-10.57056"),
        ("-0.1", "0", "-10.68628"),
        ("-1", "-0.2", "-3.544643"),
    ] {
        for x in pair(a.parse()?, b.parse()?)? {
            assert_eq!(
                x.gamma_real_at(7)?,
                SetImage::Partial(PartialRange::AtMost(upper.parse()?))
            );
        }
    }
    Ok(())
}

#[test]
fn extrema_and_oriented_finite_endpoints() -> Result {
    for (a, b, lo, hi) in [
        ("-0.9", "-0.6", "-10.57057", "-3.696932"),
        ("-0.4", "-0.1", "-10.68629", "-3.722980"),
        ("-0.9", "-0.1", "-10.68629", "-3.544643"),
        ("-1.9", "-1.1", "2.302407", "9.714807"),
    ] {
        for x in pair(a.parse()?, b.parse()?)? {
            let expected = Bounds::new(lo.parse()?, hi.parse()?)?;
            assert_eq!(defined(x.gamma_real_at(7)?)?, expected);
            assert_eq!(x.gamma_at(7)?, SetImage::Undefined);
        }
    }
    Ok(())
}

#[test]
fn independent_mpfr_points_and_positive_delegation() -> Result {
    let mut count = 0;
    for line in include_str!("../../numkit/tests/gamma.txt").lines() {
        let (a, y) = line.split_once(' ').ok_or("missing gamma value")?;
        let a: D = a.parse()?;
        let x = RealSet::from(Ball::new(a.clone(), D::ZERO)?);
        if a < D::from(-64) {
            assert_eq!(x.gamma_real_at(20), Err(RealError::Limit));
        } else if a < D::ZERO {
            assert!(defined(x.gamma_real_at(44)?)?.contains(y.parse()?));
            count += 1;
        } else {
            assert_eq!(x.gamma_real_at(20)?, x.gamma_at(20)?);
        }
    }
    assert_eq!(count, 6);
    for x in pair(D::ZERO, D::from(2))? {
        assert_eq!(x.gamma_real_at(20)?, x.gamma_at(20)?);
    }
    Ok(())
}

#[test]
fn pole_displacements_and_rounded_contact() -> Result {
    let mut exact = Context::UNLIMITED;
    for side in [-1, 1] {
        let a = exact.add(&-D::ONE, &D::new(side, 5000));
        let b = exact.add(&-D::ONE, &D::new(side * 2, 5000));
        let (a, b) = if side == 1 { (a, b) } else { (b, a) };
        for x in pair(a, b)? {
            let value = defined(x.gamma_real_at(10)?)?;
            let (low, high) = value.as_bounds();
            assert!(!value.contains_zero());
            assert_eq!(low.is_sign_negative(), side == 1);
            assert!(value.contains(D::new(-7 * side, -4999)));
            assert!(low.abs() <= D::new(11, -4999));
            assert!(high.abs() <= D::new(11, -4999));
        }
    }
    let lost = exact.add(&-D::ONE, &D::new(1, 8300));
    let [i, b] = pair(lost, D::new(-5, 1))?;
    assert!(defined(i.gamma_real_at(8)?)?.contains(D::from(-4)));
    assert_eq!(b.gamma_real_at(8), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn isolated_poles_limits_and_empty_inputs() -> Result {
    for n in 0..=64 {
        let pole = D::from(-n);
        for x in pair(pole.clone(), pole)? {
            assert_eq!(x.gamma_real_at(1)?, SetImage::Undefined);
        }
    }
    for x in pair(D::new(-641, 1), D::ONE)? {
        assert_eq!(x.gamma_real_at(10), Err(RealError::Limit));
    }
    let tiny = RealSet::from(Bounds::singleton("-1e-1000000000000000400".parse()?)?);
    assert_eq!(tiny.gamma_real_at(10), Err(RealError::Limit));
    assert_eq!(RealSet::Empty.gamma_real_at(8)?, SetImage::Empty);
    for p in [0, 81, usize::MAX] {
        assert_eq!(RealSet::Empty.gamma_real_at(p), Err(RealError::Limit));
    }
    Ok(())
}
