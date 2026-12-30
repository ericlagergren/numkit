//! Measured standard Cauchy quantiles at and near symmetry points.

use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT,
    real::{Bounds, DecimalReal as Real, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(p: D) -> Result<RealSet> {
    Ok(Bounds::singleton(p)?.into())
}

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn exact_quarters_and_algebraic_eighths() -> Result {
    let mut cx = Context::new(100)?;
    let root = Bounds::singleton(D::from(2))?.sqrt_with(&mut cx)?;
    let one = Bounds::singleton(D::ONE)?;
    let high = root.add_with(&one, &mut cx)?;
    let low = root.sub_with(&one, &mut cx)?;
    let expected = [
        high.clone().try_neg()?,
        one.clone().try_neg()?,
        low.clone().try_neg()?,
        Bounds::singleton(D::ZERO)?,
        low,
        one,
        high,
    ];
    for (i, value) in (1..=7).zip(expected) {
        let p = point(D::new(125 * i, 3))?;
        for digits in [7, 34, 68] {
            let x = defined(p.cauchy_inv_at(digits)?)?;
            let y = defined(p.cauchy_isf_at(digits)?)?;
            assert!(x.encloses(value.clone()));
            assert_eq!(x, y.try_neg()?);
            if i % 2 == 0 {
                assert_eq!(x, value);
            }
        }
    }
    Ok(())
}

#[test]
fn independently_tabulated_probabilities() -> Result {
    // The scalar table reports 150 significant digits. Widen by
    // several last places and skip tails tabulated as exactly one.
    let mut count = 0;
    for row in include_str!("../cauchy_distribution.txt").lines() {
        let mut fields = row.split_ascii_whitespace();
        let mut read = || -> Result<D> { Ok(fields.next().ok_or("missing field")?.parse()?) };
        let location = read()?.to_rational()?;
        let scale = read()?.to_rational()?;
        let argument = read()?.to_rational()?;
        let standardized = (argument - location).checked_div(&scale)?;
        let _density = read()?;
        for (upper, p) in [(false, read()?), (true, read()?)] {
            if p == D::ONE {
                continue;
            }
            let radius = D::new(1, i32::try_from(145 - p.adjusted())?);
            let measurement = RealSet::from(Ball::new(p, radius)?);
            let image = if upper {
                measurement.cauchy_isf_at(34)?
            } else {
                measurement.cauchy_inv_at(34)?
            };
            let (lo, hi) = defined(image)?.into_bounds();
            assert!(lo.to_rational()? <= standardized);
            assert!(hi.to_rational()? >= standardized);
            count += 1;
        }
    }
    assert_eq!(count, 24);
    Ok(())
}

// For 0 < t < 1/2, t ≤ tan(t) ≤ t/(1−t²/2).
fn small_tangent(d: D) -> Result<Bounds> {
    let mut cx = Context::new(100)?;
    let angle = Real::pi().enclose(110)?;
    let t = angle.mul_with(&Bounds::singleton(d)?, &mut cx)?;
    let half = Bounds::singleton(D::new(5, 1))?;
    let error = t.square_with(&mut cx)?.mul_with(&half, &mut cx)?;
    let den = Bounds::singleton(D::ONE)?.sub_with(&error, &mut cx)?;
    let high = t.div_with(&den, &mut cx)?.into_bounds().1;
    Ok(Bounds::new(t.into_bounds().0, high)?)
}

#[test]
fn offsets_far_below_one_working_unit() -> Result {
    let mut exact = Context::UNLIMITED;
    let half = D::new(5, 1);
    let d = D::new(1, 120);
    let twice = D::new(2, 120);
    let near_zero = RealSet::from(Ball::new(twice.clone(), d.clone())?);
    let near_one = RealSet::from(Ball::new(exact.sub(&D::ONE, &twice), d.clone())?);
    let near_half = RealSet::from(Ball::new(exact.add(&half, &twice), d.clone())?);
    let first = small_tangent(d.clone())?;
    let last = small_tangent(D::new(3, 120))?;
    let small = first.hull(last);
    let large = Bounds::singleton(D::ONE)?.div_with(&small, &mut Context::new(100)?)?;
    for p in [7, 34] {
        let low = defined(near_zero.cauchy_isf_at(p)?)?;
        let high = defined(near_one.cauchy_inv_at(p)?)?;
        let middle = defined(near_half.cauchy_inv_at(p)?)?;
        assert_eq!(low, high);
        assert!(high.encloses(large.clone()));
        assert!(middle.encloses(small.clone()));
        assert!(middle.as_bounds().0 > &D::ZERO);
        assert_eq!(high.as_bounds().0.adjusted(), 119);
        assert_eq!(middle.as_bounds().1.adjusted(), -120);
    }
    let center = RealSet::from(Ball::new(half.clone(), d.clone())?);
    let range = defined(center.cauchy_inv_at(16)?)?;
    let (l, h) = range.into_bounds();
    assert_eq!(l, -h);
    let tangent = RealSet::from(Ball::new(exact.sub(&D::ONE, &d), d)?);
    let end = point(exact.sub(&D::ONE, &twice))?;
    let bound = defined(end.cauchy_inv_at(16)?)?.into_bounds().0;
    let ray = SetImage::Partial(PartialRange::AtLeast(bound));
    assert_eq!(tangent.cauchy_inv_at(16)?, ray);
    Ok(())
}

#[test]
fn open_boundaries_and_partial_rays() -> Result {
    let quarter = D::new(25, 2);
    let high = D::new(75, 2);
    let below = RealSet::from(Ball::new(-&quarter, quarter.clone())?);
    let above = RealSet::from(Ball::new(D::new(125, 2), quarter.clone())?);
    for x in [below, above, point(D::ZERO)?, point(D::ONE)?] {
        assert_eq!(x.cauchy_inv_at(8)?, SetImage::Undefined);
        assert_eq!(x.cauchy_isf_at(8)?, SetImage::Undefined);
    }
    let left = RealSet::from(Bounds::new(-D::ONE, quarter)?);
    let right = RealSet::from(Bounds::new(high, D::ONE)?);
    let lower = SetImage::Partial(PartialRange::AtMost(-D::ONE));
    let upper = SetImage::Partial(PartialRange::AtLeast(D::ONE));
    assert_eq!(left.cauchy_inv_at(8)?, lower);
    assert_eq!(left.cauchy_isf_at(8)?, upper);
    assert_eq!(right.cauchy_inv_at(8)?, upper);
    assert_eq!(right.cauchy_isf_at(8)?, lower);
    let half = D::new(5, 1);
    let unit = RealSet::from(Ball::new(half.clone(), half)?);
    let full = SetImage::Partial(PartialRange::Entire);
    assert_eq!(unit.cauchy_inv_at(8)?, full);
    assert_eq!(unit.cauchy_isf_at(8)?, full);
    Ok(())
}

#[test]
fn empty_and_work_limits() -> Result {
    assert_eq!(RealSet::Empty.cauchy_inv_at(4096)?, SetImage::Empty);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(RealSet::Empty.cauchy_isf_at(p), Err(RealError::Limit));
    }
    let tiny = point(D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 1000)?)?;
    assert_eq!(tiny.cauchy_isf_at(7), Err(RealError::Unresolved));
    let wide = RealSet::from(Ball::new(D::new(6, 1), D::new(1, 11_000_000))?);
    // tan(π/10) = 0.32491969…
    let expected = Bounds::new(D::new(3_249_196, 7), D::new(3_249_197, 7))?;
    assert_eq!(defined(wide.cauchy_inv_at(7)?)?, expected);
    Ok(())
}
