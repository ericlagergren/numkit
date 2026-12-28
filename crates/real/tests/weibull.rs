//! Measured Weibull probabilities across the cumulative hazard range.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, DecimalSet as RealSet, RealError, SetImage};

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
            Some("weibull_cdf") => false,
            Some("weibull_sf") => true,
            _ => continue,
        };
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(read()?)?;
        let shape = read()?;
        let scale = read()?;
        let reference = read()?;
        for p in [7, 34, 68] {
            let image = if upper {
                x.weibull_sf_at(&shape, &scale, p)?
            } else {
                x.weibull_cdf_at(&shape, &scale, p)?
            };
            let range = defined(image)?;
            assert!(range.contains(reference.clone()), "{p} digits, {row}");
            let mut cx = Context::new(p + 8)?;
            let tolerance = cx.mul(&reference, &D::new(3, p as i32 - 1));
            assert!(range.width_with(&mut cx)? <= tolerance);
        }
        count += 1;
    }
    assert_eq!(count, 10);
    Ok(())
}

#[test]
fn exponential_law_and_series_boundary() -> Result {
    let mut cx = Context::new(110)?;
    let one = Bounds::singleton(D::ONE)?;
    let scale = D::from(2);
    for m in [49, 50, 51, 250] {
        let x = point(D::new(2 * m, 2))?;
        let survival = Bounds::singleton(D::new(-m, 2))?.exp_with(&mut cx)?;
        let cumulative = one.sub_with(&survival, &mut cx)?;
        let cdf = defined(x.weibull_cdf_at(&D::ONE, &scale, 68)?)?;
        let sf = defined(x.weibull_sf_at(&D::ONE, &scale, 68)?)?;
        assert!(cdf.encloses(cumulative));
        assert!(sf.encloses(survival));
        assert!(cdf.add_with(&sf, &mut cx)?.contains(D::ONE));
    }
    let tiny = D::new(1, 400);
    let x = point(tiny.clone())?;
    let cdf = defined(x.weibull_cdf_at(&D::ONE, &D::ONE, 34)?)?;
    assert!(cdf.as_bounds().0 > &D::ZERO);
    assert!(cdf.contains(tiny));
    assert!(defined(x.weibull_sf_at(&D::ONE, &D::ONE, 34)?)?.contains(D::ONE));
    Ok(())
}

#[test]
fn adjacent_to_scale_and_exact_equality() -> Result {
    // Keep x/scale equal to 1 ± 10^(-100) under a common rescaling.
    let shape = D::new(1, -100);
    let scale = D::new(1, -80);
    let mut cx = Context::UNLIMITED;
    for offset in [D::new(-1, 100), D::new(1, 100)] {
        let t = cx.add(&D::ONE, &offset);
        let scaled = point(cx.mul(&t, &scale))?;
        let unit = point(t)?;
        let a = defined(scaled.weibull_sf_at(&shape, &scale, 34)?)?;
        let b = defined(unit.weibull_sf_at(&shape, &D::ONE, 34)?)?;
        assert!(a.intersection(b).is_some());
    }
    let shape = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let x = point(scale.clone())?;
    let sf = defined(x.weibull_sf_at(&shape, &scale, 34)?)?;
    let reference = Bounds::singleton(-D::ONE)?.exp_with(&mut Context::new(70)?)?;
    assert!(sf.encloses(reference));
    Ok(())
}

#[test]
fn log_hazard_overflow_and_far_tails() -> Result {
    // Both products shape × ln(x) overflow the working context. Only
    // their ordering relative to the two window boundaries matters.
    let k = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let x = point(D::new(1, 1))?;
    let y = point(D::from(10))?;
    let small = defined(x.weibull_cdf_at(&k, &D::ONE, 16)?)?;
    let far = defined(y.weibull_sf_at(&k, &D::ONE, 16)?)?;
    assert_eq!(small.as_bounds().0, &D::ZERO);
    assert_eq!(small.as_bounds().1.adjusted(), -445);
    assert_eq!(far.as_bounds().0, &D::ZERO);
    assert_eq!(far.as_bounds().1.adjusted(), -1295);
    assert!(defined(x.weibull_sf_at(&k, &D::ONE, 16)?)?.contains(D::ONE));
    assert!(defined(y.weibull_cdf_at(&k, &D::ONE, 16)?)?.contains(D::ONE));
    let full = RealSet::from(Bounds::new(D::new(1, 1), D::from(10))?);
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    assert_eq!(defined(full.weibull_sf_at(&k, &D::ONE, 16)?)?, unit);
    Ok(())
}

#[test]
fn nonpositive_arguments_and_mixed_inputs() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let tangent = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let left = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let k = D::new(75, 2);
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    for x in [left, tangent, point(-D::ONE)?] {
        assert_eq!(defined(x.weibull_cdf_at(&k, &D::ONE, 16)?)?, zero);
        assert_eq!(defined(x.weibull_sf_at(&k, &D::ONE, 16)?)?, one);
    }
    let half = D::new(5, 1);
    let right = RealSet::from(Ball::new(half.clone(), half)?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    let crossing = RealSet::from(Bounds::new(-huge, D::ONE)?);
    let end = point(D::ONE)?;
    let high = defined(end.weibull_cdf_at(&k, &D::ONE, 16)?)?;
    let low = defined(end.weibull_sf_at(&k, &D::ONE, 16)?)?;
    let cdf = Bounds::new(D::ZERO, high.into_bounds().1)?;
    let sf = Bounds::new(low.into_bounds().0, D::ONE)?;
    for x in [right, mixed, crossing] {
        assert_eq!(defined(x.weibull_cdf_at(&k, &D::ONE, 16)?)?, cdf);
        assert_eq!(defined(x.weibull_sf_at(&k, &D::ONE, 16)?)?, sf);
    }
    Ok(())
}

#[test]
fn empty_and_limits() -> Result {
    let x = RealSet::Empty;
    let empty = x.weibull_cdf_at(&D::ONE, &D::ONE, 4096)?;
    assert_eq!(empty, SetImage::Empty);
    for bad in [D::NAN, D::INFINITY, D::NEG_INFINITY, -D::ONE, D::ZERO] {
        let shape = x.weibull_cdf_at(&bad, &D::ONE, 8);
        let scale = x.weibull_sf_at(&D::ONE, &bad, 8);
        assert_eq!(shape, Err(RealError::Domain));
        assert_eq!(scale, Err(RealError::Domain));
    }
    for p in [0, 4097, usize::MAX] {
        let image = x.weibull_sf_at(&D::ONE, &D::ONE, p);
        assert_eq!(image, Err(RealError::Limit));
    }
    Ok(())
}
