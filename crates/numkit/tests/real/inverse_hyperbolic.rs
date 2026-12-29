//! Lazy refinement and original-measurement domains at ±1.

use numkit::{
    Ball, Decimal as D, MAX_EXPONENT,
    real::{Bounds, DecimalReal as Real, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

use super::Probe;

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

#[test]
fn point_reductions() -> Test {
    // Three arguments with different reductions all give ln(2).
    let log = Real::from(2).ln().enclose(48)?;
    let a = Real::try_from(D::new(75, 2))?;
    let b = Real::try_from(D::new(125, 2))?;
    let c = Real::try_from(D::new(6, 1))?;
    assert_eq!(a.asinh().enclose(48)?, log);
    assert_eq!(b.acosh().enclose(48)?, log);
    assert_eq!(c.atanh().enclose(48)?, log);
    // Large argument, both signs, and cancellation near one.
    let big = Real::try_from(D::new(1, -80))?;
    let y = big.clone().asinh().enclose(25)?;
    let lo = "184.8999546200836000308565484".parse()?;
    let hi = "184.8999546200836000308565485".parse()?;
    assert_eq!(y, Bounds::new(lo, hi)?);
    assert_eq!((-big).asinh().enclose(25)?, y.try_neg()?);
    let near = Real::from(1) + Real::try_from(D::new(1, 30))?;
    let lo = "1.41421356237309504880e-15".parse()?;
    let hi = "1.41421356237309504881e-15".parse()?;
    assert_eq!(near.acosh().enclose(35)?, Bounds::new(lo, hi)?);
    let half = Real::try_from(D::new(-5, 1))?;
    let x = half.atanh().enclose(8)?;
    assert_eq!(x.to_string(), "[-0.54930615, -0.54930614]");
    Ok(())
}

#[test]
fn domain_or_retry() -> Test {
    for n in [-2, -1, 1, 2] {
        let y = Real::from(n).atanh();
        assert_eq!(y.enclose(3), Err(RealError::Domain));
    }
    let near = Real::try_from(D::new(99999, 5))?;
    let lower = (-&near).atanh();
    for x in [near.clone().atanh(), lower, near.clone().acosh()] {
        let short = x.at_width(2, 3);
        assert_eq!(short, Err(RealError::Unresolved));
    }
    assert_eq!(near.clone().acosh().enclose(3), Err(RealError::Domain));
    let value = near.atanh().enclose(6)?;
    assert_eq!(value.to_string(), "[6.103033, 6.103034]");
    Ok(())
}

#[test]
fn charge_terms_and_share_nodes() -> Test {
    let goal = numkit::real::Accuracy::absolute(D::new(1, 8));
    let zero = Real::from(0);
    let one = Real::from(1);
    for x in [zero.clone().asinh(), one.acosh(), zero.atanh()] {
        let mut report = x.evaluator();
        report.step()?;
        assert!(goal.satisfied(
            report.bounds().ok_or("missing bounds")?,
            &mut numkit::Context::new(16)?
        )?);
        assert_eq!(report.progress().series_terms, 0);
        assert_eq!(
            report.bounds().ok_or("bounds")?.clone(),
            Bounds::singleton(D::ZERO)?
        );
    }

    for x in [
        Real::from(3).asinh(),
        Real::from(2).acosh(),
        Real::try_from(D::new(6, 1))?.atanh(),
    ] {
        let mut full = x.evaluator();
        full.step()?;
        assert!(goal.satisfied(
            full.bounds().ok_or("missing bounds")?,
            &mut numkit::Context::new(16)?
        )?);

        assert_eq!(full.progress().passes, 1);

        let mut doubled = (&x + &x).evaluator();
        doubled.step()?;
        assert!(goal.satisfied(
            doubled.bounds().ok_or("missing bounds")?,
            &mut numkit::Context::new(16)?
        )?);

        assert_eq!(doubled.progress().nodes_evaluated, 3);
        assert_eq!(
            doubled.progress().series_terms,
            full.progress().series_terms
        );
    }
    Ok(())
}

/// The same measurement represented by endpoints and by center and radius.
fn measurements(lo: i128, hi: i128, scale: i32) -> Test<[RealSet; 2]> {
    let interval = Bounds::new(D::new(lo, scale), D::new(hi, scale))?;
    let center = D::new(5 * (lo + hi), scale + 1);
    let radius = D::new(5 * (hi - lo), scale + 1);
    Ok([interval.into(), Ball::new(center, radius)?.into()])
}

#[test]
fn measured_closed_domains() -> Test {
    for x in measurements(-75, 75, 2)? {
        let y = Bounds::new(D::new(-6932, 4), D::new(6932, 4))?;
        assert_eq!(x.asinh_at(4)?, SetImage::Defined(y));
    }
    for x in measurements(1, 3, 0)? {
        let y = Bounds::new(D::ZERO, D::new(17628, 4))?;
        assert_eq!(x.acosh_at(5)?, SetImage::Defined(y));
    }
    for x in measurements(0, 1, 0)? {
        let zero = PartialRange::Bounded(Bounds::singleton(D::ZERO)?);
        assert_eq!(x.acosh_at(1)?, SetImage::Partial(zero));
    }
    for x in measurements(0, 99999, 5)? {
        assert_eq!(x.acosh_at(2)?, SetImage::Undefined);
    }
    for x in measurements(99999, 125000, 5)? {
        let y = Bounds::new(D::ZERO, D::new(6932, 4))?;
        let expected = SetImage::Partial(PartialRange::Bounded(y));
        assert_eq!(x.acosh_at(4)?, expected);
    }
    let outside = D::from_parts(true, 1u8.into(), MAX_EXPONENT + 1)?;
    let touch = RealSet::from(Bounds::new(outside, D::ONE)?);
    let zero = PartialRange::Bounded(Bounds::singleton(D::ZERO)?);
    assert_eq!(touch.acosh_at(1)?, SetImage::Partial(zero));

    // The lower endpoint would overflow, but every valid input lies
    // in the upper half. The surviving endpoint is 10^MAX_EXPONENT.
    let center: D = format!("-8e{MAX_EXPONENT}").parse()?;
    let radius: D = format!("9e{MAX_EXPONENT}").parse()?;
    let huge = RealSet::from(Ball::new(center, radius)?);
    let y = Bounds::new(D::ZERO, D::new(23025851, -11))?;
    let expected = SetImage::Partial(PartialRange::Bounded(y));
    assert_eq!(huge.acosh_at(8)?, expected);
    Ok(())
}

#[test]
fn measured_open_domain() -> Test {
    for x in measurements(-6, 6, 1)? {
        let y = Bounds::new(D::new(-6932, 4), D::new(6932, 4))?;
        assert_eq!(x.atanh_at(4)?, SetImage::Defined(y));
    }
    for x in measurements(-10, 6, 1)? {
        let ray = PartialRange::AtMost(D::new(6932, 4));
        assert_eq!(x.atanh_at(4)?, SetImage::Partial(ray));
    }
    for x in measurements(-6, 20, 1)? {
        let ray = PartialRange::AtLeast(D::new(-6932, 4));
        assert_eq!(x.atanh_at(4)?, SetImage::Partial(ray));
    }
    for x in measurements(-2, 1, 0)? {
        let all = SetImage::Partial(PartialRange::Entire);
        assert_eq!(x.atanh_at(1)?, all);
    }
    for (lo, hi) in [(-2, -1), (-1, -1), (1, 1), (1, 2), (2, 3)] {
        for x in measurements(lo, hi, 0)? {
            assert_eq!(x.atanh_at(1)?, SetImage::Undefined);
        }
    }
    for x in measurements(-99999, 99999, 5)? {
        assert_eq!(x.atanh_at(4), Err(RealError::Unresolved));
        assert!(matches!(x.atanh_at(5)?, SetImage::Defined(_)));
    }
    for x in measurements(-100000, 99999, 5)? {
        assert_eq!(x.atanh_at(4), Err(RealError::Unresolved));
        let ray = PartialRange::AtMost(D::new(61031, 4));
        assert_eq!(x.atanh_at(5)?, SetImage::Partial(ray));
    }

    // The irrelevant endpoint exceeds the arithmetic range. The ball
    // starts at zero, and the intersection needs only [0, 1].
    let m: D = format!("9e{MAX_EXPONENT}").parse()?;
    let huge = RealSet::from(Ball::new(m.clone(), m)?);
    let ray = PartialRange::AtLeast(D::ZERO);
    assert_eq!(huge.atanh_at(1)?, SetImage::Partial(ray));
    Ok(())
}

#[test]
fn empty_and_invalid_precision() {
    for f in [RealSet::asinh_at, RealSet::acosh_at, RealSet::atanh_at] {
        assert_eq!(f(&RealSet::Empty, 1), Ok(SetImage::Empty));
        assert_eq!(f(&RealSet::Empty, 0), Err(RealError::Limit));
    }
}
