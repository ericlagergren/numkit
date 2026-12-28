//! Measured log-normal quantiles, standard normal limits and symmetry.

use numkit::{Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn reference_tails_and_cancellation() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/closed_distributions.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let upper = match fields.next() {
            Some("lognormal_inv") => false,
            Some("lognormal_isf") => true,
            _ => continue,
        };
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(read()?)?;
        let mu = read()?;
        let sigma = read()?;
        let reference = read()?;
        let image = if upper {
            x.lognormal_isf_at(&mu, &sigma, 34)?
        } else {
            x.lognormal_inv_at(&mu, &sigma, 34)?
        };
        let range = defined(image)?;
        let mut cx = Context::new(42)?;
        let tolerance = cx.mul(&reference, &D::new(3, 33));
        assert!(range.contains(reference), "{row}");
        assert!(range.width_with(&mut cx)? <= tolerance);
        count += 1;
    }
    assert_eq!(count, 9);
    Ok(())
}

#[test]
fn symmetry_and_measured_complements() -> Result {
    let mu = D::new(5, 1);
    let sigma = D::new(875, 3);
    let mut cx = Context::new(72)?;
    let expected = Bounds::singleton(D::ONE)?.exp_with(&mut cx)?;
    // At the same probability the two quantiles multiply to exp(2 mu).
    for t in [D::new(125, 3), D::new(1, 120)] {
        let p = point(t)?;
        let x = defined(p.lognormal_inv_at(&mu, &sigma, 34)?)?;
        let y = defined(p.lognormal_isf_at(&mu, &sigma, 34)?)?;
        let product = x.mul_with(&y, &mut cx)?;
        assert!(product.encloses(expected.clone()));
    }

    let mut exact = Context::UNLIMITED;
    let center = exact.sub(&D::ONE, &D::new(2, 120));
    let radius = D::new(1, 120);
    let p = RealSet::from(Ball::new(center, radius.clone())?);
    let q = RealSet::from(Bounds::new(radius, D::new(3, 120))?);
    let a = defined(p.lognormal_inv_at(&mu, &sigma, 16)?)?;
    let b = defined(q.lognormal_isf_at(&mu, &sigma, 16)?)?;
    assert_eq!(a, b);
    assert!(a.as_bounds().0 > &D::ONE);
    Ok(())
}

#[test]
fn exact_zero_and_normal_work_boundary() -> Result {
    let inv = |x: &RealSet| x.lognormal_inv_at(&D::ZERO, &D::ONE, 7);
    let isf = |x: &RealSet| x.lognormal_isf_at(&D::ZERO, &D::ONE, 7);
    let zero = Bounds::singleton(D::ZERO)?;
    let p = point(-D::ZERO)?;
    let q = point(D::ONE)?;
    assert_eq!(defined(inv(&p)?)?, zero);
    assert_eq!(defined(isf(&q)?)?, zero);
    assert_eq!(isf(&p)?, SetImage::Undefined);
    assert_eq!(inv(&q)?, SetImage::Undefined);

    // The standard normal survival at 64 lies between these two values.
    let allowed = point(D::new(1, 890))?;
    let small = defined(inv(&allowed)?)?;
    assert!(small.as_bounds().0 > &D::ZERO);
    assert!(small.as_bounds().1 < &D::ONE);
    let beyond = point(D::new(1, 900))?;
    assert_eq!(inv(&beyond), Err(RealError::Limit));
    assert_eq!(isf(&beyond), Err(RealError::Limit));
    let below_grid = point(D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 1000)?)?;
    assert_eq!(isf(&below_grid), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn partial_rays_and_closed_support() -> Result {
    let inv = |x: &RealSet| x.lognormal_inv_at(&D::ZERO, &D::ONE, 16);
    let isf = |x: &RealSet| x.lognormal_isf_at(&D::ZERO, &D::ONE, 16);
    let half = D::new(5, 1);
    let a = RealSet::from(Bounds::new(D::ZERO, half.clone())?);
    let b = RealSet::from(Bounds::new(half.clone(), D::ONE)?);
    let lower = Bounds::new(D::ZERO, D::ONE)?;
    let ray = SetImage::Partial(PartialRange::AtLeast(D::ONE));
    assert_eq!(defined(inv(&a)?)?, lower);
    assert_eq!(defined(isf(&b)?)?, lower);
    assert_eq!(isf(&a)?, ray);
    assert_eq!(inv(&b)?, ray);

    let left = RealSet::from(Bounds::new(-D::ONE, half.clone())?);
    let right = RealSet::from(Bounds::new(half, D::from(2))?);
    let partial = SetImage::Partial(PartialRange::Bounded(lower));
    assert_eq!(inv(&left)?, partial);
    assert_eq!(isf(&right)?, partial);
    let full = RealSet::from(Ball::new(D::ZERO, D::from(2))?);
    let all = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(inv(&full)?, all);
    assert_eq!(isf(&full)?, all);
    Ok(())
}

#[test]
fn extreme_scales_and_parameters() -> Result {
    let half = point(D::new(5, 1))?;
    let one = Bounds::singleton(D::ONE)?;
    for exponent in [-MAX_EXPONENT, MAX_EXPONENT] {
        let scale = D::from_parts(false, 9u8.into(), exponent)?;
        let image = half.lognormal_inv_at(&D::ZERO, &scale, 34)?;
        assert_eq!(defined(image)?, one);
    }
    let p = point(D::new(25, 2))?;
    let scale = D::new(1, -40);
    let tiny = defined(p.lognormal_inv_at(&D::ZERO, &scale, 16)?)?;
    assert_eq!(tiny.as_bounds().0, &D::ZERO);
    assert!(tiny.as_bounds().1 > &D::ZERO);
    let huge = p.lognormal_isf_at(&D::ZERO, &scale, 16);
    assert_eq!(huge, Err(RealError::Arithmetic(ConversionError::Range)));

    let x = RealSet::Empty;
    let empty = x.lognormal_inv_at(&D::ZERO, &D::ONE, 4096)?;
    assert_eq!(empty, SetImage::Empty);
    let bad = x.lognormal_isf_at(&D::NAN, &D::ONE, 16);
    assert_eq!(bad, Err(RealError::Domain));
    let bad = x.lognormal_inv_at(&D::ZERO, &D::ZERO, 16);
    assert_eq!(bad, Err(RealError::Domain));
    let bad = x.lognormal_inv_at(&D::ZERO, &D::ONE, usize::MAX);
    assert_eq!(bad, Err(RealError::Limit));
    Ok(())
}
