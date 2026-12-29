//! Both standard normal tails, including inputs where a rounded CDF is one.
use numkit::{
    Ball, Context, Decimal as D,
    real::{
        Accuracy, Bounds, DecimalReal as Real, DecimalSet as RealSet, Limits, RealError, SetImage,
        Stop,
    },
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn references() -> Result<Vec<(D, Bounds, Bounds)>> {
    let mut entries = Vec::new();
    for line in include_str!("normal.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut row = line.split_whitespace();
        let mut read = || -> Result<D> { Ok(row.next().ok_or("incomplete fixture")?.parse()?) };
        entries.push((
            read()?,
            Bounds::new(read()?, read()?)?,
            Bounds::new(read()?, read()?)?,
        ));
        assert!(row.next().is_none());
    }
    assert_eq!(entries.len(), 25);
    Ok(entries)
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(bounds) => Ok(bounds),
        other => Err(format!("missing measurement, got {other:?}").into()),
    }
}

#[test]
fn arb_relative_accuracy_and_outward_grids() -> Result {
    for (t, cdf, sf) in references()? {
        let point = Real::try_from(t.clone())?;
        for (f, target) in [(point.clone().normal_cdf(), &cdf), (point.normal_sf(), &sf)] {
            let result = f.evaluate(Accuracy::relative(D::new(1, 48)), Limits::new(160));
            let y = result.result()?;
            assert!(y.encloses(target.clone()), "lazy at {t}, got {y}");
            let (a, b) = y.into_bounds();
            assert!(&b - &a <= &a * D::new(1, 48));
        }
        let x = RealSet::from(Bounds::singleton(t.clone())?);
        for p in [1, 16, 70] {
            let mut cx = Context::new(p)?;
            for (image, target) in [(x.normal_cdf_at(p)?, &cdf), (x.normal_sf_at(p)?, &sf)] {
                let y = defined(image)?;
                assert!(y.encloses(target.clone()), "at {t}, p={p}, got {y}");
                assert_eq!(y, target.round_with(&mut cx)?, "at {t}, p={p}");
            }
        }
    }
    Ok(())
}

#[test]
fn monotone_images_across_both_switches_and_zero() -> Result {
    let samples = references()?;
    for (lo, hi) in [
        (-64, 64),
        (-40, -10),
        (-11, -8),
        (-1, 8),
        (10, 11),
        (16, 64),
    ] {
        let a = D::from(lo);
        let b = D::from(hi);
        let interval = Bounds::new(a.clone(), b.clone())?;
        let ball = Ball::new(
            D::new(i128::from(lo + hi) * 5, 1),
            D::new(i128::from(hi - lo) * 5, 1),
        )?;
        let (_, c_lo, s_hi) = samples.iter().find(|v| v.0 == a).ok_or("lower")?;
        let (_, c_hi, s_lo) = samples.iter().find(|v| v.0 == b).ok_or("upper")?;
        let mut cx = Context::new(24)?;
        let expected_cdf = c_lo.clone().hull(c_hi.clone()).round_with(&mut cx)?;
        let expected_sf = s_lo.clone().hull(s_hi.clone()).round_with(&mut cx)?;
        for x in [RealSet::from(interval), RealSet::from(ball)] {
            let y = defined(x.normal_cdf_at(24)?)?;
            let z = defined(x.normal_sf_at(24)?)?;
            assert_eq!(y, expected_cdf);
            assert_eq!(z, expected_sf);
            for (_, c, s) in samples.iter().filter(|v| a <= v.0 && v.0 <= b) {
                assert!(y.encloses(c.clone()) && z.encloses(s.clone()));
            }
        }
    }
    Ok(())
}

#[test]
fn small_tail_survives_rounding_to_one() -> Result {
    let mut cx = Context::new(16)?;
    for n in [10, 11, 40, 64] {
        let right = RealSet::from(Bounds::singleton(D::from(n))?);
        let left = RealSet::from(Bounds::singleton(D::from(-n))?);
        let cdf = defined(right.normal_cdf_at(16)?)?;
        let sf = defined(right.normal_sf_at(16)?)?;
        assert_eq!(sf, defined(left.normal_cdf_at(16)?)?);
        assert_eq!(cdf, defined(left.normal_sf_at(16)?)?);
        let indirect = Bounds::singleton(D::ONE)?.sub_with(&cdf, &mut cx)?;
        assert!(indirect.contains_zero());
        assert!(!sf.contains_zero());
        assert!(indirect.encloses(sf.clone()));
        assert!(sf.add_with(&cdf, &mut cx)?.contains(D::ONE));
    }
    Ok(())
}

#[test]
fn exact_center_empty_sets_and_limits() -> Result {
    let half = Bounds::singleton(D::new(5, 1))?;
    for zero in [D::ZERO, -D::ZERO] {
        let t = Real::try_from(zero.clone())?;
        assert_eq!(t.clone().normal_cdf().enclose(5)?, half);
        assert_eq!(t.normal_sf().enclose(5)?, half);
        let x = RealSet::from(Bounds::singleton(zero)?);
        assert_eq!(defined(x.normal_cdf_at(1)?)?, half);
        assert_eq!(defined(x.normal_sf_at(4096)?)?, half);
    }
    assert_eq!(RealSet::Empty.normal_cdf_at(5)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.normal_sf_at(5)?, SetImage::Empty);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(RealSet::Empty.normal_sf_at(p), Err(RealError::Limit));
    }
    for invalid in [Real::from(65).normal_sf(), Real::from(-65).normal_cdf()] {
        assert_eq!(invalid.enclose(5), Err(RealError::Limit));
    }
    let outside = Real::try_from(D::from(64) + D::new(1, 40))?.normal_sf();
    assert_eq!(
        outside.enclose_with_limit(5, 16),
        Err(RealError::Unresolved)
    );
    assert_eq!(outside.enclose_with_limit(5, 64), Err(RealError::Limit));
    let crossing = RealSet::from(Ball::new(D::from(-64), D::new(1, 20))?);
    assert_eq!(crossing.normal_cdf_at(5), Err(RealError::Limit));
    Ok(())
}

#[test]
fn limited_lazy_work_and_precision() -> Result {
    let tail = Real::from(40).normal_sf();
    let goal = Accuracy::relative(D::new(1, 36));
    let coarse = tail.evaluate(goal.clone(), Limits::new(16));
    assert_eq!(coarse.stop, Stop::Precision);
    assert_eq!(coarse.result(), Err(RealError::Unresolved));
    let fine = tail.evaluate(goal.clone(), Limits::new(128));
    assert_eq!(fine.stop, Stop::Satisfied);
    assert!(fine.passes > 1);
    for max_terms in [0, 1, 7, 9, 12] {
        let limits = Limits {
            max_terms,
            ..Limits::new(128)
        };
        let partial = tail.evaluate(goal.clone(), limits);
        assert_eq!(partial.stop, Stop::Work);
        assert_eq!(partial.work.terms, max_terms);
        assert_eq!(partial.bounds, None);
    }
    Ok(())
}
