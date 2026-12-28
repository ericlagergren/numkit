//! Weibull density, mode and singular support contacts.

use numkit::{Ball, Context, Decimal as D, MAX_EXPONENT, MAX_PRECISION};
use numkit_real::{Bounds, PartialRange, RealError, RealSet, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
const HALF: D = D::new(5, 1);
const TWO: D = D::new(2, 0);

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn pdf(x: &RealSet, k: &D, scale: &D, p: usize) -> Result<Bounds> {
    match x.weibull_pdf_at(k, scale, p)? {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn scalar_references_and_near_scale() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/closed_distributions.txt").lines() {
        let Some(row) = row.strip_prefix("weibull_pdf ") else {
            continue;
        };
        let mut fields = row.split_ascii_whitespace();
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = point(read()?)?;
        let k = read()?;
        let scale = read()?;
        let reference = read()?;
        for p in [7, 34, 68] {
            let range = pdf(&x, &k, &scale, p)?;
            assert!(range.contains(reference.clone()), "{p}, {row}");
            let mut cx = Context::new(p + 8)?;
            let tolerance = cx.mul(&reference, &D::new(3, p as i32 - 1));
            assert!(range.width_with(&mut cx)? <= tolerance);
        }
        count += 1;
    }
    assert_eq!(count, 5);
    Ok(())
}

#[test]
fn arb_extrema_and_recovered_tail() -> Result {
    // For k = 1 and x/scale = 2.31e18, exp(−x/scale) alone would
    // underflow. Arb uses the direct formula with a wider exponent range.
    let mut count = 0;
    for row in include_str!("weibull_pdf.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let x = RealSet::from(Bounds::new(read()?, read()?)?);
        let k = read()?;
        let scale = read()?;
        let min = Bounds::new(read()?, read()?)?;
        let max = Bounds::new(read()?, read()?)?;
        let outer = Bounds::new(min.into_bounds().0, max.into_bounds().1)?;
        for p in [7, 34, 256] {
            let mut cx = Context::new(p)?;
            let (lo, hi) = outer.round_with(&mut cx)?.into_bounds();
            let allowed = Bounds::new(cx.next_minus(&lo), cx.next_plus(&hi))?;
            let actual = pdf(&x, &k, &scale, p)?;
            assert!(actual.encloses(outer.clone()), "{p}, {x:?}, {actual:?}");
            assert!(allowed.encloses(actual), "{p}, {x:?}");
        }
        count += 1;
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn origin_and_straddling_by_shape() -> Result {
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let negative = RealSet::from(Ball::new(-TWO, D::ONE)?);
    let zero = Bounds::singleton(D::ZERO)?;
    for k in [HALF, D::ONE, TWO] {
        assert_eq!(pdf(&negative, &k, &TWO, 16)?, zero);
    }
    for x in [
        point(-D::ZERO)?,
        RealSet::from(Ball::new(D::ZERO, D::ZERO)?),
    ] {
        assert_eq!(x.weibull_pdf_at(&HALF, &TWO, 16)?, SetImage::Undefined);
        assert_eq!(pdf(&x, &D::ONE, &TWO, 16)?, Bounds::singleton(HALF)?);
        assert_eq!(pdf(&x, &TWO, &TWO, 16)?, zero);
    }
    let left = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    let tangent = RealSet::from(Ball::new(-&huge, huge.clone())?);
    let half = Bounds::new(D::ZERO, HALF)?;
    for x in [left, tangent] {
        let contact = SetImage::Partial(PartialRange::Bounded(zero.clone()));
        assert_eq!(x.weibull_pdf_at(&HALF, &TWO, 16)?, contact);
        assert_eq!(pdf(&x, &D::ONE, &TWO, 16)?, half);
        assert_eq!(pdf(&x, &TWO, &TWO, 16)?, zero);
    }
    let right = RealSet::from(Bounds::new(D::ZERO, TWO)?);
    let ball = RealSet::from(Ball::new(D::ONE, D::ONE)?);
    let end = pdf(&point(TWO)?, &HALF, &TWO, 16)?.into_bounds().0;
    assert!(end > D::ZERO);
    for x in [right, ball] {
        let ray = SetImage::Partial(PartialRange::AtLeast(end.clone()));
        assert_eq!(x.weibull_pdf_at(&HALF, &TWO, 16)?, ray);
        let y = pdf(&x, &D::ONE, &TWO, 16)?;
        assert_eq!(y.as_bounds().1, &HALF);
        assert!(*y.as_bounds().0 > D::ZERO);
    }
    let crossing = RealSet::from(Bounds::new(-huge, TWO)?);
    let mixed = RealSet::from(Ball::new(D::ZERO, TWO)?);
    for x in [crossing, mixed] {
        let ray = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
        assert_eq!(x.weibull_pdf_at(&HALF, &TWO, 16)?, ray);
        assert_eq!(pdf(&x, &D::ONE, &TWO, 16)?, half);
        assert_eq!(
            pdf(&x, &TWO, &TWO, 5)?,
            Bounds::new(D::ZERO, D::new(42889, 5))?
        );
    }
    Ok(())
}

#[test]
fn projection_cannot_create_a_singularity() -> Result {
    let tiny = |v: u8, offset| D::from_parts(false, v.into(), -MAX_EXPONENT - offset);
    let input =
        |offset| -> Result<RealSet> { Ok(Ball::new(tiny(2, offset)?, tiny(1, offset)?)?.into()) };
    let x = input(400)?;
    assert!(matches!(x.bounds_at(64)?, SetImage::Defined(v) if v.contains_zero()));
    let exact = RealSet::from(Bounds::new(tiny(1, 400)?, tiny(3, 400)?)?);
    let y = pdf(&x, &HALF, &D::ONE, 16)?;
    assert_eq!(y, pdf(&exact, &HALF, &D::ONE, 16)?);
    assert!(*y.as_bounds().0 > D::ZERO);
    let too_small = input(9000)?;
    let image = too_small.weibull_pdf_at(&HALF, &D::ONE, 16);
    assert_eq!(image, Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn scale_and_overflowing_hazard() -> Result {
    let scale = D::new(1, -70);
    let k = D::new(1, -100);
    let e = Bounds::singleton(-D::ONE)?.exp_with(&mut Context::new(80)?)?;
    let x = point(scale.clone())?;
    let mut cx = Context::new(70)?;
    let factor = Bounds::singleton(D::new(1, -30))?;
    assert!(pdf(&x, &k, &scale, 34)?.encloses(factor.mul_with(&e, &mut cx)?));
    let huge = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    for p in [1, 16] {
        let tiny = Context::new(p)?.next_plus(&D::ZERO);
        let expected = Bounds::new(D::ZERO, tiny)?;
        for x in [point(D::new(1, 1))?, point(D::from(10))?] {
            assert_eq!(pdf(&x, &huge, &D::ONE, p)?, expected);
        }
    }
    Ok(())
}

#[test]
fn remote_tail_includes_coefficient_digits() -> Result {
    let e = MAX_EXPONENT + MAX_PRECISION as i64;
    let k = D::from_parts(false, 10u8.into(), e)?;
    let x = D::from_parts(false, 1u8.into(), -e)?;
    assert_eq!(k.adjusted() - x.adjusted(), 2 * e + 1);
    let tiny = Context::new(16)?.next_plus(&D::ZERO);
    let expected = Bounds::new(D::ZERO, tiny)?;
    assert_eq!(pdf(&point(x)?, &k, &D::ONE, 16)?, expected);
    Ok(())
}

#[test]
fn empty_and_limits() -> Result {
    let x = RealSet::Empty;
    assert_eq!(x.weibull_pdf_at(&D::ONE, &D::ONE, 256)?, SetImage::Empty);
    for bad in [D::NAN, D::INFINITY, D::NEG_INFINITY, -D::ONE, D::ZERO] {
        assert_eq!(x.weibull_pdf_at(&bad, &D::ONE, 8), Err(RealError::Domain));
        assert_eq!(x.weibull_pdf_at(&D::ONE, &bad, 8), Err(RealError::Domain));
    }
    for p in [0, 257, usize::MAX] {
        assert_eq!(x.weibull_pdf_at(&D::ONE, &D::ONE, p), Err(RealError::Limit));
    }
    let scale = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 500)?;
    let at_zero = point(D::ZERO)?.weibull_pdf_at(&D::ONE, &scale, 16);
    assert_eq!(at_zero, Err(RealError::Limit));
    Ok(())
}
