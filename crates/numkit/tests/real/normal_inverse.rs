//! Monotone inversion of Gaussian tail enclosures, including the range boundary.
use numkit::{
    Ball, Context, Decimal as D,
    real::{
        Accuracy, Bounds, DecimalReal as Real, DecimalSet as RealSet, Limits, RealError, SetImage,
        Stop,
    },
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn references() -> Result<Vec<(D, Bounds)>> {
    let mut out = Vec::new();
    for line in include_str!("normal_inverse.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let [p, a, b]: [D; 3] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "invalid fixture")?;
        out.push((p, Bounds::new(a, b)?));
    }
    assert_eq!(out.len(), 13);
    Ok(out)
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        _ => Err("missing defined image".into()),
    }
}

#[test]
fn independent_arb_endpoints() -> Result {
    for (p, target) in references()? {
        let point = Real::try_from(p.clone())?;
        for (x, y) in [
            (point.clone().normal_isf(), target.clone()),
            (point.normal_inv(), target.clone().try_neg()?),
        ] {
            let goal = Accuracy::relative(D::new(1, 24));
            let report = x.evaluate(goal, Limits::new(128));
            let result = report.result()?;
            assert!(result.encloses(y), "{p} got {result}");
        }
        let input = RealSet::from(Bounds::singleton(p.clone())?);
        let mut cx = Context::new(22)?;
        let result = defined(input.normal_isf_at(22)?)?;
        assert_eq!(result, target.round_with(&mut cx)?, "p={p}");
        let cdf = defined(input.normal_inv_at(22)?)?;
        assert_eq!(cdf, result.try_neg()?, "p={p}");
    }
    Ok(())
}

#[test]
fn measured_monotone_ranges() -> Result {
    let values = references()?;
    for (lo, hi) in [("0.025", "0.975"), ("0.125", "0.5"), ("0.5", "0.875")] {
        let (a, x) = values
            .iter()
            .find(|(p, _)| p.to_string() == lo)
            .ok_or("missing lower")?;
        let (b, y) = values
            .iter()
            .find(|(p, _)| p.to_string() == hi)
            .ok_or("missing upper")?;
        let half = D::new(5, 1);
        let interval = Bounds::new(a.clone(), b.clone())?;
        let ball = Ball::new((a + b) * &half, (b - a) * &half)?;
        let mut cx = Context::new(12)?;
        let expected = x.clone().hull(y.clone()).round_with(&mut cx)?;
        for measured in [RealSet::from(interval), RealSet::from(ball)] {
            assert_eq!(defined(measured.normal_isf_at(12)?)?, expected);
            assert_eq!(
                defined(measured.normal_inv_at(12)?)?,
                expected.clone().try_neg()?
            );
        }
    }
    Ok(())
}

#[test]
fn inverse_round_trips_at_exact_probes() -> Result {
    // The true root can be exactly the point at which the sign test is ambiguous.
    for x in [0, 1, 8, 16, 40] {
        let r = Real::from(x);
        let inverse = r.normal_sf().normal_isf();
        let out = inverse.enclose_with_limit(12, 128)?;
        assert!(out.contains(D::from(x)), "x={x} got {out}");
        let width = out.width_with(&mut Context::new(20)?)?;
        assert!(width <= D::new(1, 12));
    }
    Ok(())
}

#[test]
fn domain_and_supported_range() -> Result {
    for v in [-1, 0, 1, 2] {
        assert_eq!(
            Real::from(v).normal_inv().enclose(3),
            Err(RealError::Domain)
        );
        let x = RealSet::from(Bounds::singleton(D::from(v))?);
        assert_eq!(x.normal_isf_at(7)?, SetImage::Undefined);
    }
    let half = Real::try_from(D::new(5, 1))?;
    assert_eq!(
        half.clone().normal_inv().enclose(8)?,
        Bounds::singleton(D::ZERO)?
    );
    assert_eq!(half.normal_isf().enclose(8)?, Bounds::singleton(D::ZERO)?);
    assert_eq!(RealSet::Empty.normal_inv_at(3)?, SetImage::Empty);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(RealSet::Empty.normal_inv_at(p), Err(RealError::Limit));
    }
    for measurement in [
        RealSet::from(Bounds::new(D::ZERO, D::new(2, 1))?),
        RealSet::from(Ball::new(D::new(9, 1), D::new(1, 1))?),
    ] {
        assert_eq!(measurement.normal_isf_at(10), Err(RealError::Limit));
    }
    let beyond = Real::try_from(D::new(1, 893))?.normal_isf();
    assert_eq!(beyond.enclose_with_limit(8, 128), Err(RealError::Limit));
    // An input grid meeting one does not establish an invalid probability.
    let almost_one: D = format!("0.{}", "9".repeat(40)).parse()?;
    let quantile = Real::try_from(almost_one)?.normal_inv();
    assert_eq!(
        quantile.enclose_with_limit(5, 16),
        Err(RealError::Unresolved)
    );
    assert!(quantile.enclose_with_limit(5, 128)?.as_bounds().0 > &D::from(13));
    Ok(())
}

#[test]
fn work_and_precision_stops() -> Result {
    let r = Real::try_from(D::new(25, 3))?.normal_inv();
    let goal = Accuracy::absolute(D::new(1, 32));
    let coarse = r.evaluate(goal.clone(), Limits::new(16));
    assert_eq!(coarse.stop, Stop::Precision);
    assert_eq!(coarse.result(), Err(RealError::Unresolved));
    for max_terms in [0, 1, 7, 100] {
        let limits = Limits {
            max_terms,
            ..Limits::new(128)
        };
        let report = r.evaluate(goal.clone(), limits);
        assert_eq!(report.stop, Stop::Work);
        assert_eq!(report.work.terms, max_terms);
        assert_eq!(report.result(), Err(RealError::Limit));
    }
    let fine = r.evaluate(goal, Limits::new(128));
    assert_eq!(fine.stop, Stop::Satisfied);
    assert!(fine.passes > 1);
    Ok(())
}

#[test]
fn ambiguous_boundary_requires_refinement() -> Result {
    // Q(64) lies strictly between these adjacent decimal probabilities.
    let below = Real::try_from("2.2883644360680101866218328e-892".parse::<D>()?)?.normal_isf();
    let above = Real::try_from("2.2883644360680101866218329e-892".parse::<D>()?)?.normal_isf();
    for expression in [&below, &above] {
        assert_eq!(
            expression.enclose_with_limit(4, 16),
            Err(RealError::Unresolved)
        );
    }
    assert_eq!(below.enclose_with_limit(4, 128), Err(RealError::Limit));
    let result = above.enclose_with_limit(12, 128)?;
    let (l, h) = result.into_bounds();
    assert!(l > D::from(63) && h <= D::from(64));
    // Rounding the measurement to a grid ending at 1 proves no domain error.
    let almost_one: D = format!("0.{}", "9".repeat(100)).parse()?;
    let measured = RealSet::from(Bounds::singleton(almost_one)?);
    assert_eq!(measured.normal_inv_at(1), Err(RealError::Unresolved));
    assert!(defined(measured.normal_inv_at(50)?)?.as_bounds().0 > &D::from(21));
    Ok(())
}
