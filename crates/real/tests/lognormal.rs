//! Measured log-normal probabilities and the boundary of the normal kernel.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, DecimalReal as Real, DecimalSet as RealSet, RealError, SetImage};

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
            Some("lognormal_cdf") => false,
            Some("lognormal_sf") => true,
            _ => continue,
        };
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(read()?)?;
        let mu = read()?;
        let sigma = read()?;
        let reference = read()?;
        for p in [7, 34, 68] {
            let image = if upper {
                x.lognormal_sf_at(&mu, &sigma, p)?
            } else {
                x.lognormal_cdf_at(&mu, &sigma, p)?
            };
            let range = defined(image)?;
            assert!(range.contains(reference.clone()), "{p} digits, {row}");
            let mut cx = Context::new(p + 8)?;
            let tolerance = cx.mul(&reference, &D::new(3, p as i32 - 1));
            assert!(range.width_with(&mut cx)? <= tolerance);
        }
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

// Repeated integration by parts gives Q(x) = φ(x)/x times
// 1 - 1/x² + 3/x⁴ - 15/x⁶ + ... with the sign of the next term
// for the remainder. Use consecutive sums at x=64.
fn boundary_reference() -> Result<Bounds> {
    let mut cx = Context::new(90)?;
    let integer = |n: i32| Bounds::singleton(D::from(n));
    let square = integer(4096)?;
    let mut term = integer(1)?;
    let mut sum = term.clone();
    for j in 1..=20 {
        term = term.mul_with(&integer(2 * j - 1)?, &mut cx)?;
        term = term.div_with(&square, &mut cx)?;
        sum = if j % 2 == 1 {
            sum.sub_with(&term, &mut cx)?
        } else {
            sum.add_with(&term, &mut cx)?
        };
    }
    let next = term.mul_with(&integer(41)?, &mut cx)?;
    let next = next.div_with(&square, &mut cx)?;
    let lower = sum.sub_with(&next, &mut cx)?;
    let series = Bounds::new(lower.into_bounds().0, sum.into_bounds().1)?;
    let pi = Real::pi().enclose(85)?;
    let twice = pi.add_with(&pi, &mut cx)?;
    let root = twice.sqrt_with(&mut cx)?;
    let scale = root.mul_with(&integer(64)?, &mut cx)?;
    let e = integer(-2048)?.exp_with(&mut cx)?;
    Ok(series.mul_with(&e, &mut cx)?.div_with(&scale, &mut cx)?)
}

#[test]
fn beyond_standard_normal_limits() -> Result {
    let x = point(D::ONE)?;
    let reference = boundary_reference()?;
    let boundary = defined(x.lognormal_sf_at(&D::from(-64), &D::ONE, 34)?)?;
    assert_eq!(boundary.as_bounds().0.adjusted(), -892);
    assert!(boundary.encloses(reference));
    let lower = defined(x.lognormal_cdf_at(&D::from(64), &D::ONE, 34)?)?;
    assert_eq!(boundary, lower);

    let coarse = Bounds::new(D::ZERO, boundary.into_bounds().1)?;
    let far = defined(x.lognormal_sf_at(&D::from(-80), &D::ONE, 34)?)?;
    let near = defined(x.lognormal_cdf_at(&D::from(80), &D::ONE, 34)?)?;
    assert_eq!(far, coarse);
    assert_eq!(near, coarse);
    let other = defined(x.lognormal_sf_at(&D::from(80), &D::ONE, 34)?)?;
    assert!(other.contains(D::ONE));
    assert!(other.as_bounds().0 > &D::new(99, 2));
    Ok(())
}

#[test]
fn cancellation_beyond_the_guard_budget_still_covers_the_input() -> Result {
    // The location and ln(2) agree far beyond the working precision.
    // This is uncertainty on a positive singleton, with no support clip.
    let argument = Bounds::singleton(D::from(2))?;
    let log = argument.ln_with(&mut Context::new(624)?)?;
    let mu = log.into_bounds().0;
    let x = RealSet::from(argument);
    let sigma = D::new(1, 600);
    let unit = Bounds::new(D::ZERO, D::ONE)?;
    assert_eq!(defined(x.lognormal_cdf_at(&mu, &sigma, 16)?)?, unit);
    assert_eq!(defined(x.lognormal_sf_at(&mu, &sigma, 16)?)?, unit);
    Ok(())
}

#[test]
fn support_contacts_and_order() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let negative = RealSet::from(Ball::new(D::from(-2), D::ONE)?);
    let tangent = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let left = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    for x in [negative, tangent, left, point(-D::ZERO)?] {
        assert_eq!(defined(x.lognormal_cdf_at(&D::ZERO, &D::ONE, 16)?)?, zero);
        assert_eq!(defined(x.lognormal_sf_at(&D::ZERO, &D::ONE, 16)?)?, one);
    }
    let half = D::new(5, 1);
    let right = RealSet::from(Ball::new(half.clone(), half.clone())?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::ONE)?);
    let crossing = RealSet::from(Bounds::new(-huge, D::ONE)?);
    let cdf = Bounds::new(D::ZERO, half.clone())?;
    let sf = Bounds::new(half, D::ONE)?;
    for x in [right, mixed, crossing] {
        assert_eq!(defined(x.lognormal_cdf_at(&D::ZERO, &D::ONE, 7)?)?, cdf);
        assert_eq!(defined(x.lognormal_sf_at(&D::ZERO, &D::ONE, 7)?)?, sf);
    }
    Ok(())
}

#[test]
fn parameter_and_precision_limits() -> Result {
    let x = RealSet::Empty;
    let valid = x.lognormal_cdf_at(&D::ZERO, &D::ONE, 4096)?;
    assert_eq!(valid, SetImage::Empty);
    for bad in [D::NAN, D::INFINITY, D::NEG_INFINITY] {
        let image = x.lognormal_cdf_at(&bad, &D::ONE, 8);
        assert_eq!(image, Err(RealError::Domain));
    }
    for bad in [D::SNAN, D::INFINITY, -D::ONE, D::ZERO, -D::ZERO] {
        let image = x.lognormal_sf_at(&D::ZERO, &bad, 8);
        assert_eq!(image, Err(RealError::Domain));
    }
    for p in [0, 4097, usize::MAX] {
        let image = x.lognormal_sf_at(&D::ZERO, &D::ONE, p);
        assert_eq!(image, Err(RealError::Limit));
    }
    let one = point(D::ONE)?;
    let half = Bounds::singleton(D::new(5, 1))?;
    for exponent in [-MAX_EXPONENT, MAX_EXPONENT] {
        let scale = D::from_parts(false, 1u8.into(), exponent)?;
        let image = one.lognormal_cdf_at(&D::ZERO, &scale, 8)?;
        assert_eq!(defined(image)?, half);
    }
    Ok(())
}
