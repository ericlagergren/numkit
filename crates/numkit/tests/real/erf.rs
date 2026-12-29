//! Gaussian error functions on lazy points and uncertain inputs.
use super::Probe;
use numkit::{
    Ball, Bid64, Context, Decimal, Rounding,
    real::{Accuracy, Bounds, DecimalReal as Real, DecimalSet as RealSet, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn references() -> Result<Vec<(Decimal, Bounds, Bounds)>> {
    let mut entries = Vec::new();
    for line in include_str!("erf.txt")
        .lines()
        .filter(|line| !line.starts_with('#'))
    {
        let mut row = line.split_whitespace();
        let x = row.next().ok_or("missing argument")?.parse()?;
        let mut next = || -> Result<Bounds> {
            Ok(Bounds::new(
                row.next().ok_or("missing lower endpoint")?.parse()?,
                row.next().ok_or("missing upper endpoint")?.parse()?,
            )?)
        };
        entries.push((x, next()?, next()?));
        assert!(row.next().is_none());
    }
    assert_eq!(entries.len(), 15);
    Ok(entries)
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("expected a defined measurement, got {other:?}").into()),
    }
}

#[test]
fn arb_points_and_outward_endpoints() -> Result {
    for (t, erf, erfc) in references()? {
        let point = Real::try_from(t.clone())?;
        for (f, reference) in [(point.clone().erf(), &erf), (point.erfc(), &erfc)] {
            let y = f.enclose(60)?;
            assert!(y.encloses(reference.clone()), "lazy at {t}, got {y}");
            let (lo, hi) = y.into_bounds();
            assert!(hi - lo <= Decimal::new(1, 60));
        }

        let x = RealSet::from(Bounds::singleton(t.clone())?);
        for p in [1, 16, 70] {
            let mut cx = Context::new(p)?;
            for (image, reference) in [(x.erf_at(p)?, &erf), (x.erfc_at(p)?, &erfc)] {
                let y = defined(image)?;
                assert!(
                    y.encloses(reference.clone()),
                    "measurement at {t}, p={p}, got {y}"
                );
                // These particular cases achieve the same grid as the independent bounds.
                assert_eq!(y, reference.round_with(&mut cx)?, "at {t}, p={p}");
            }
        }
    }
    Ok(())
}

#[test]
fn monotone_images_of_intervals_and_balls() -> Result {
    let samples = references()?;
    for (lo, hi) in [(-8, 8), (-4, 1), (4, 8)] {
        let a = Decimal::from(lo);
        let b = Decimal::from(hi);
        let interval = Bounds::new(a.clone(), b.clone())?;
        let ball = Ball::new(
            Decimal::new(i128::from(lo + hi) * 5, 1),
            Decimal::new(i128::from(hi - lo) * 5, 1),
        )?;
        let mut cx = Context::new(20)?;
        let (_, e_lo, c_hi) = samples.iter().find(|v| v.0 == a).ok_or("lower")?;
        let (_, e_hi, c_lo) = samples.iter().find(|v| v.0 == b).ok_or("upper")?;
        let expected = e_lo.clone().hull(e_hi.clone()).round_with(&mut cx)?;
        let complement = c_lo.clone().hull(c_hi.clone()).round_with(&mut cx)?;
        for x in [RealSet::from(interval), RealSet::from(ball)] {
            let y = defined(x.erf_at(20)?)?;
            let z = defined(x.erfc_at(20)?)?;
            assert_eq!(y, expected);
            assert_eq!(z, complement);
            for (_, e, c) in samples.iter().filter(|v| a <= v.0 && v.0 <= b) {
                assert!(y.encloses(e.clone()) && z.encloses(c.clone()));
            }
        }
    }
    Ok(())
}

#[test]
fn signed_zero_tiny_argument_and_empty() -> Result {
    for zero in [Decimal::ZERO, -Decimal::ZERO] {
        let x = Real::try_from(zero.clone())?;
        let y = x.clone().erf().round_to::<Bid64>(Rounding::HalfEven)?;
        assert!(y.is_zero());
        assert!(!y.is_sign_negative());
        assert_eq!(x.erfc().enclose(10)?, Bounds::singleton(Decimal::ONE)?);
    }
    let t = Decimal::new(-1, 200_000);
    let report = Real::try_from(t.clone())?
        .erf()
        .at_accuracy(Accuracy::relative(Decimal::new(1, 12)), 32);
    let y = report?;
    let (lo, hi) = y.into_bounds();
    assert!(lo > &t + &t && hi < t);
    assert_eq!(RealSet::Empty.erf_at(8)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.erfc_at(8)?, SetImage::Empty);
    Ok(())
}

#[test]
fn limits_and_cancellation() -> Result {
    let tail = Real::from(8).erfc();
    let goal = Accuracy::relative(Decimal::new(1, 20));
    let mut eval = tail.evaluator();
    eval.step()?;
    let mut cx = Context::new(128)?;
    if let Some(b) = eval.bounds() {
        assert!(!goal.satisfied(b, &mut cx)?);
    }
    let work = eval.progress().series_terms;
    eval.refine_with(&cx)?;
    let fine = eval.bounds().ok_or("inconclusive")?;
    assert!(goal.satisfied(fine, &mut cx)?);
    assert!(eval.progress().series_terms > work);
    let (lo, hi) = fine.clone().into_bounds();
    assert!(lo > Decimal::new(1, 29) && hi < Decimal::new(12, 30));
    let tail = Real::from(9).erfc().bounds_with(&Context::new(64)?)?;
    let (lo, hi) = tail.as_bounds();
    assert!(lo > &Decimal::new(4, 37) && hi < &Decimal::new(5, 37));
    assert!(Real::from(-9).erf().enclose(5)?.contains(-Decimal::ONE));
    let outside = Real::try_from(Decimal::from(8) + Decimal::new(1, 40))?.erf();
    assert!(
        !outside
            .bounds_with(&Context::new(64)?)?
            .contains(Decimal::ONE)
    );
    let x = RealSet::from(Bounds::new(Decimal::ZERO, Decimal::from(9))?);
    assert_eq!(x.erfc_at(20), Err(RealError::Limit));
    for p in [0, 4097, usize::MAX] {
        assert_eq!(RealSet::Empty.erf_at(p), Err(RealError::Limit));
    }
    Ok(())
}
