//! Scale-family gamma enclosures and consistency with chi-square.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT};
use numkit_real::{Bounds, RealError, RealSet, SetImage};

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
fn scalar_distribution_references() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/gamma_distribution.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let shape = fields.next().ok_or("missing shape")?;
        if !matches!(shape, "0.5" | "1" | "2.5" | "4" | "12" | "50") {
            continue;
        }
        let shape = shape.parse()?;
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let scale = read()?;
        let x = point(read()?)?;
        let _density = read()?;
        let cdf = read()?;
        let sf = read()?;
        for p in [7, 34, 68] {
            let lower = defined(x.gamma_cdf_at(&shape, &scale, p)?)?;
            let upper = defined(x.gamma_sf_at(&shape, &scale, p)?)?;
            assert!(lower.contains(cdf.clone()), "{p} digits, {row}");
            assert!(upper.contains(sf.clone()), "{p} digits, {row}");
        }
        count += 1;
    }
    assert_eq!(count, 6);
    Ok(())
}

#[test]
fn rescaled_half_integer_density_integrals() -> Result {
    let mut exact = Context::UNLIMITED;
    let scale = D::new(3125, 3);
    let mut count = 0;
    for row in include_str!("gamma_half.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let n: i128 = fields.next().ok_or("index")?.parse()?;
        let shape = D::new(10 * n + 5, 1);
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(exact.mul(&scale, &read()?))?;
        let lower = Bounds::new(read()?, read()?)?;
        let upper = Bounds::new(read()?, read()?)?;
        let cdf = defined(x.gamma_cdf_at(&shape, &scale, 34)?)?;
        let sf = defined(x.gamma_sf_at(&shape, &scale, 34)?)?;
        assert!(cdf.encloses(lower));
        assert!(sf.encloses(upper));
        count += 1;
    }
    assert_eq!(count, 24);
    Ok(())
}

#[test]
fn exponential_and_chi_square_identities() -> Result {
    let mut cx = Context::new(90)?;
    let one = Bounds::singleton(D::ONE)?;
    let scale = D::from(3);
    let x = point(D::ONE)?;
    let ratio = one.div_with(&Bounds::singleton(scale.clone())?, &mut cx)?;
    let tail = ratio.try_neg()?.exp_with(&mut cx)?;
    let complement = one.sub_with(&tail, &mut cx)?;
    assert!(defined(x.gamma_sf_at(&D::ONE, &scale, 34)?)?.encloses(tail));
    assert!(defined(x.gamma_cdf_at(&D::ONE, &scale, 34)?)?.encloses(complement));

    let scale = D::from(2);
    let crossing = RealSet::from(Ball::new(D::ONE, D::from(2))?);
    let edge = point(D::from(128))?;
    for df in [1, 2, 3, 50, 127, 128] {
        let shape = D::new(5 * i128::from(df), 1);
        for t in [&crossing, &edge] {
            let cdf = t.gamma_cdf_at(&shape, &scale, 16)?;
            let sf = t.gamma_sf_at(&shape, &scale, 16)?;
            assert_eq!(cdf, t.chi_square_cdf_at(df, 16)?);
            assert_eq!(sf, t.chi_square_sf_at(df, 16)?);
        }
    }
    Ok(())
}

#[test]
fn support_and_scaling_limits() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let below = RealSet::from(Bounds::new(-huge, D::ZERO)?);
    let zero = Bounds::singleton(D::ZERO)?;
    let one = Bounds::singleton(D::ONE)?;
    let half = D::new(5, 1);
    assert_eq!(defined(below.gamma_cdf_at(&half, &D::ONE, 8)?)?, zero);
    assert_eq!(defined(below.gamma_sf_at(&half, &D::ONE, 8)?)?, one);

    let mut work = Context::new(32)?;
    let x = point(work.next_plus(&D::ZERO))?;
    let tiny = defined(x.gamma_cdf_at(&D::ONE, &D::from(2), 16)?)?;
    assert_eq!(tiny.as_bounds().0, &D::ZERO);
    assert!(tiny.as_bounds().1 > &D::ZERO);

    // A slightly excessive positive bound cannot be rounded into range.
    let mut exact = Context::UNLIMITED;
    let excess = point(exact.add(&D::from(32), &D::new(1, 100)))?;
    let error = excess.gamma_sf_at(&half, &half, 7);
    assert_eq!(error, Err(RealError::Limit));
    let tail = defined(excess.gamma_sf_at(&D::ONE, &half, 7)?)?;
    assert!(tail.as_bounds().0 > &D::ZERO);
    Ok(())
}

#[test]
fn exact_shape_and_parameter_checks() -> Result {
    let x = RealSet::Empty;
    for df in 1u32..=128 {
        let shape = D::new(5 * i128::from(df), 1);
        let digits = if df.is_multiple_of(2) { 4096 } else { 256 };
        let valid = x.gamma_cdf_at(&shape, &D::ONE, digits)?;
        assert_eq!(valid, SetImage::Empty);
        let excessive = x.gamma_sf_at(&shape, &D::ONE, digits + 1);
        assert_eq!(excessive, Err(RealError::Limit));
    }
    let mut exact = Context::UNLIMITED;
    let near = exact.add(&D::new(5, 1), &D::new(1, 120));
    for unsupported in [near, D::new(325, 2), D::new(645, 1), D::new(1, -500)] {
        let image = x.gamma_sf_at(&unsupported, &D::ONE, 1);
        assert_eq!(image, Err(RealError::Limit));
    }
    for bad in [D::ZERO, -D::ONE, D::NAN, D::INFINITY] {
        let shape = x.gamma_cdf_at(&bad, &D::ONE, 16);
        let scale = x.gamma_sf_at(&D::ONE, &bad, 16);
        assert_eq!(shape, Err(RealError::Domain));
        assert_eq!(scale, Err(RealError::Domain));
    }
    let image = x.gamma_cdf_at(&D::ONE, &D::ONE, 0);
    assert_eq!(image, Err(RealError::Limit));
    Ok(())
}
