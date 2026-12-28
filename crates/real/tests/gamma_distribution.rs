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
        let shape: D = shape.parse()?;
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let scale = read()?;
        let x = point(read()?)?;
        let density = read()?;
        let cdf = read()?;
        let sf = read()?;
        for p in [7, 34, 68] {
            if shape.is_integer() {
                let pdf = defined(x.gamma_pdf_at(&shape, &scale, p)?)?;
                assert!(pdf.contains(density.clone()), "{p} digits, {row}");
            }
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

#[test]
fn density_at_zero_and_outside_support() -> Result {
    let one = D::ONE;
    let scale = D::from(3);
    let zero = SetImage::Defined(Bounds::singleton(D::ZERO)?);
    let boundary = point(-D::ZERO)?;
    let at_zero = defined(boundary.gamma_pdf_at(&one, &scale, 3)?)?;
    assert_eq!(at_zero, Bounds::new(D::new(333, 3), D::new(334, 3))?);
    assert_eq!(boundary.gamma_pdf_at(&D::from(2), &scale, 3)?, zero);
    assert_eq!(point(-D::ONE)?.gamma_pdf_at(&one, &scale, 3)?, zero);
    // Including a negative argument changes the minimum, even when
    // the nonnegative part of the original measurement is just zero.
    let tangent = RealSet::from(Ball::new(-D::ONE, D::ONE)?);
    let crossed = RealSet::from(Bounds::new(-D::ONE, D::ONE)?);
    let whole = Bounds::new(D::ZERO, D::new(334, 3))?;
    for x in [tangent, crossed] {
        assert_eq!(defined(x.gamma_pdf_at(&one, &scale, 3)?)?, whole);
        assert_eq!(
            defined(x.chi_square_pdf_at(2, 7)?)?,
            Bounds::new(D::ZERO, D::new(5, 1))?
        );
    }
    let start = RealSet::from(Bounds::new(D::ZERO, D::from(3))?);
    let support = defined(start.gamma_pdf_at(&one, &scale, 3)?)?;
    assert_eq!(support, Bounds::new(D::new(122, 3), D::new(334, 3))?);
    Ok(())
}

#[test]
fn density_modes_and_every_even_chi_square_identity() -> Result {
    let scale = D::new(25, 2);
    let shape = D::from(3);
    let half = D::new(5, 1);
    // At x=1/2, t=x/scale=2 and the maximum is 8 exp(−2).
    let peak = defined(point(half.clone())?.gamma_pdf_at(&shape, &scale, 34)?)?;
    let mut cx = Context::new(100)?;
    let weight = cx.exp_certified(&D::from(-2));
    assert!(peak.contains(cx.mul(&D::from(8), &weight)));
    let x = RealSet::from(Ball::new(half.clone(), half)?);
    let range = defined(x.gamma_pdf_at(&shape, &scale, 34)?)?;
    assert_eq!(range, Bounds::new(D::ZERO, peak.into_bounds().1)?);

    // Integrate the recurrence scale=2, x=6, using independent
    // higher-precision point calculations of each density.
    let x = point(D::from(6))?;
    let weight = cx.exp_certified(&D::from(-3));
    let mut expected = cx.div(&weight, &D::from(2));
    for m in 1..=64u32 {
        let df = 2 * m;
        let gamma = x.gamma_pdf_at(&D::from(m), &D::from(2), 34)?;
        let chi = x.chi_square_pdf_at(df, 34)?;
        assert_eq!(gamma, chi);
        assert!(defined(chi)?.contains(expected.clone()));
        let next = cx.mul(&expected, &D::from(3));
        expected = cx.div(&next, &D::from(m));
    }
    Ok(())
}

#[test]
fn scale_restores_tiny_exponentials() -> Result {
    // mpmath at 145 and 260 digits. With u=x/s, evaluate
    // (k*ln(u)−u−ln(k!))/ln(10) − log10(s) before taking powers of ten.
    for (shape, unit, exponent, value) in [
        (
            1,
            2_302_585_092_994_046_200u64,
            -400,
            "8.16320921935420910432614113167027131993237462462723108152453e-999999999999999825",
        ),
        (
            64,
            4_605_170_185_988_092_400u64,
            -MAX_EXPONENT + 100,
            "2.04627051445551509591804800888052409371336596322051957676219e-999999999999999461",
        ),
    ] {
        let rate = D::from_parts(false, unit.into(), exponent)?;
        let scale = D::from_parts(false, 1u8.into(), exponent)?;
        let x = point(rate)?;
        let target: D = value.parse()?;
        for p in [7, 16, 34] {
            let density = defined(x.gamma_pdf_at(&D::from(shape), &scale, p)?)?;
            assert!(density.contains(target.clone()), "{p} digits, {density}");
            assert!(density.as_bounds().0 > &D::ZERO);
            let mut cx = Context::new(80)?;
            let max_width = cx.mul(&target, &D::new(2, p as i32 - 1));
            assert!(density.width_with(&mut cx)? <= max_width);
        }
    }
    // Beyond the cutoff even a large amplification cannot produce
    // a representable positive density.
    let exponent = -MAX_EXPONENT + 10;
    let scale = D::from_parts(false, 1u8.into(), exponent)?;
    let x = point(D::from_parts(false, 1u8.into(), exponent + 19)?)?;
    let density = defined(x.gamma_pdf_at(&D::from(64), &scale, 16)?)?;
    assert_eq!(density.as_bounds().0, &D::ZERO);
    assert_eq!(
        density.as_bounds().1,
        &Context::new(16)?.next_plus(&D::ZERO)
    );
    Ok(())
}

#[test]
fn density_parameter_and_arithmetic_limits() -> Result {
    let empty = RealSet::Empty;
    let one = D::ONE;
    assert_eq!(
        empty.gamma_pdf_at(&D::from(64), &one, 4096)?,
        SetImage::Empty
    );
    assert_eq!(empty.chi_square_pdf_at(128, 4096)?, SetImage::Empty);
    assert_eq!(empty.chi_square_pdf_at(0, 8), Err(RealError::Domain));
    for bad in [D::ZERO, -D::ONE, D::NAN, D::INFINITY] {
        assert_eq!(empty.gamma_pdf_at(&one, &bad, 16), Err(RealError::Domain));
        assert_eq!(empty.gamma_pdf_at(&bad, &one, 16), Err(RealError::Domain));
    }
    for shape in [D::new(5, 1), D::new(15, 1), D::from(65)] {
        assert_eq!(empty.gamma_pdf_at(&shape, &one, 16), Err(RealError::Limit));
    }
    for (df, p) in [(1, 8), (127, 8), (130, 8), (2, 0), (2, 4097)] {
        assert_eq!(empty.chi_square_pdf_at(df, p), Err(RealError::Limit));
    }
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 1)?;
    let x = point(D::ZERO)?;
    assert_eq!(x.gamma_pdf_at(&one, &tiny, 16), Err(RealError::Limit));
    Ok(())
}
