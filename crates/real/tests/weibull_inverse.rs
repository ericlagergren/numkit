//! Measured Weibull quantiles, inverse survival and probability boundaries.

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
            Some("weibull_inv") => false,
            Some("weibull_isf") => true,
            _ => continue,
        };
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(read()?)?;
        let shape = read()?;
        let scale = read()?;
        let reference = read()?;
        for p in [7, 34, 68] {
            let image = if upper {
                x.weibull_isf_at(&shape, &scale, p)?
            } else {
                x.weibull_inv_at(&shape, &scale, p)?
            };
            let range = defined(image)?;
            assert!(range.contains(reference.clone()), "{p} digits, {row}");
            let mut cx = Context::new(p + 8)?;
            let tolerance = cx.mul(&reference, &D::new(3, p as i32 - 1));
            assert!(range.width_with(&mut cx)? <= tolerance);
        }
        count += 1;
    }
    assert_eq!(count, 9);
    Ok(())
}

#[test]
fn exponential_law_and_opposite_ordering() -> Result {
    let a = D::new(25, 2);
    let b = D::new(875, 3);
    let p = RealSet::from(Bounds::new(a.clone(), b.clone())?);
    let q = RealSet::from(Bounds::new(D::new(125, 3), D::new(75, 2))?);
    let scale = D::from(2);
    let inv = defined(p.weibull_inv_at(&D::ONE, &scale, 34)?)?;
    let isf = defined(q.weibull_isf_at(&D::ONE, &scale, 34)?)?;
    assert_eq!(inv, isf);
    let mut cx = Context::new(80)?;
    let x = Bounds::new(a, b)?;
    let one = Bounds::singleton(D::ONE)?;
    let log = one.sub_with(&x, &mut cx)?.ln_with(&mut cx)?;
    let expected = log.mul_with(&Bounds::singleton(-scale)?, &mut cx)?;
    assert!(inv.encloses(expected));
    Ok(())
}

#[test]
fn preserve_tiny_probability_and_complement() -> Result {
    let d = D::new(1, 120);
    let mut exact = Context::UNLIMITED;
    let center = exact.sub(&D::ONE, &D::new(2, 120));
    let near_one = RealSet::from(Ball::new(center, d.clone())?);
    let near_zero = RealSet::from(Bounds::new(d.clone(), D::new(3, 120))?);
    let one = D::ONE;
    for p in [7, 34] {
        let high = defined(near_one.weibull_inv_at(&one, &one, p)?)?;
        let tail = defined(near_zero.weibull_isf_at(&one, &one, p)?)?;
        assert_eq!(high, tail);
        assert!(high.as_bounds().0 > &D::from(275));
        assert!(high.as_bounds().1 < &D::from(277));
        let low = defined(near_zero.weibull_inv_at(&one, &one, p)?)?;
        let reflected = defined(near_one.weibull_isf_at(&one, &one, p)?)?;
        assert_eq!(low, reflected);
        assert!(low.as_bounds().0 > &D::ZERO);
        assert!(low.contains(d.clone()));
        assert!(low.as_bounds().1 < &D::new(4, 120));
    }
    let touch = RealSet::from(Ball::new(exact.sub(&one, &d), d)?);
    let boundary = point(D::new(2, 120))?;
    let finite = defined(boundary.weibull_isf_at(&one, &one, 16)?)?;
    let ray = PartialRange::AtLeast(finite.into_bounds().0);
    assert_eq!(
        touch.weibull_inv_at(&one, &one, 16)?,
        SetImage::Partial(ray)
    );
    let left = defined(touch.weibull_isf_at(&one, &one, 16)?)?;
    assert_eq!(left.as_bounds().0, &D::ZERO);
    Ok(())
}

#[test]
fn finite_boundary_open_limit_and_disjoint_inputs() -> Result {
    let k = D::from(2);
    let inv = |x: &RealSet| x.weibull_inv_at(&k, &D::ONE, 16);
    let isf = |x: &RealSet| x.weibull_isf_at(&k, &D::ONE, 16);
    let zero = Bounds::singleton(D::ZERO)?;
    let p = point(-D::ZERO)?;
    let q = point(D::ONE)?;
    assert_eq!(defined(inv(&p)?)?, zero);
    assert_eq!(defined(isf(&q)?)?, zero);
    assert_eq!(inv(&q)?, SetImage::Undefined);
    assert_eq!(isf(&p)?, SetImage::Undefined);

    let left = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let right = RealSet::from(Ball::new(D::from(2), D::ONE)?);
    let finite = SetImage::Partial(PartialRange::Bounded(zero));
    assert_eq!(inv(&left)?, finite);
    assert_eq!(isf(&right)?, finite);
    assert_eq!(inv(&right)?, SetImage::Undefined);
    assert_eq!(isf(&left)?, SetImage::Undefined);

    let full = RealSet::from(Bounds::new(-D::ONE, D::from(2))?);
    let ray = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(inv(&full)?, ray);
    assert_eq!(isf(&full)?, ray);
    for outside in [point(-D::ONE)?, point(D::from(2))?] {
        assert_eq!(inv(&outside)?, SetImage::Undefined);
        assert_eq!(isf(&outside)?, SetImage::Undefined);
    }
    Ok(())
}

#[test]
fn underflow_overflow_and_input_limits() -> Result {
    let k = D::new(1, 40);
    let half = point(D::new(5, 1))?;
    let small = defined(half.weibull_inv_at(&k, &D::ONE, 34)?)?;
    assert_eq!(small.as_bounds().0, &D::ZERO);
    assert!(small.as_bounds().1 > &D::ZERO);
    let high = point(D::new(75, 2))?.weibull_inv_at(&k, &D::ONE, 34);
    assert_eq!(high, Err(RealError::Arithmetic(ConversionError::Range)));
    let tiny = point(D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 1000)?)?;
    let error = tiny.weibull_isf_at(&D::ONE, &D::ONE, 7);
    assert_eq!(error, Err(RealError::Unresolved));

    let x = RealSet::Empty;
    let empty = x.weibull_isf_at(&D::ONE, &D::ONE, 4096)?;
    assert_eq!(empty, SetImage::Empty);
    let bad = x.weibull_inv_at(&D::ZERO, &D::ONE, 16);
    assert_eq!(bad, Err(RealError::Domain));
    let bad = x.weibull_isf_at(&D::ONE, &D::NAN, 16);
    assert_eq!(bad, Err(RealError::Domain));
    for p in [0, 4097, usize::MAX] {
        let image = x.weibull_inv_at(&D::ONE, &D::ONE, p);
        assert_eq!(image, Err(RealError::Limit));
    }
    Ok(())
}
