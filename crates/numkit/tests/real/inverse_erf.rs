//! Monotone inverse Gaussian error functions over open domains.

use numkit::{
    Ball, Context, Decimal as D,
    real::{Bounds, PartialRange, RealError, RealSet, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn point(x: D) -> Result<RealSet> {
    Ok(Bounds::singleton(x)?.into())
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn pair(a: D, b: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let sum = exact.add(&a, &b);
    let span = exact.sub(&b, &a);
    let c = exact.div(&sum, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([Bounds::new(a, b)?.into(), ball(c, r)?])
}

fn defined(y: SetImage) -> Result<Bounds> {
    match y {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

#[test]
fn paired_arb_inverses_through_the_far_normal_tail() -> Result {
    let mut count = 0;
    for row in include_str!("inverse_erf_ranges.txt").lines() {
        let [x, y, lo, hi]: [D; 4] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected four values")?;
        let p = if x == D::new(1, 100) { 128 } else { 24 };
        let expected = Bounds::new(lo, hi)?.round_with(&mut Context::new(p)?)?;
        assert_eq!(defined(point(x)?.erf_inv_at(p)?)?, expected);
        assert_eq!(defined(ball(y, D::ZERO)?.erfc_inv_at(p)?)?, expected);
        count += 2;
    }
    assert_eq!(count, 16);
    Ok(())
}

#[test]
fn order_reversal_and_round_trip() -> Result {
    let mut exact = Context::UNLIMITED;
    let t = D::new(25, 2);
    let x = D::new(75, 2);
    let c = exact.sub(&D::ONE, &x);
    let d = exact.add(&D::ONE, &t);
    let [a, ab] = pair(-&t, x.clone())?;
    let [b, bb] = pair(c.clone(), d.clone())?;
    let y = defined(a.erf_inv_at(12)?)?;
    assert_eq!(defined(ab.erf_inv_at(12)?)?, y);
    assert_eq!(defined(b.erfc_inv_at(12)?)?, y);
    assert_eq!(defined(bb.erfc_inv_at(12)?)?, y);
    let result = RealSet::from(y);
    assert!(defined(result.erf_at(17)?)?.encloses(Bounds::new(-t, x)?));
    assert!(defined(result.erfc_at(17)?)?.encloses(Bounds::new(c, d)?));
    Ok(())
}

#[test]
fn exact_open_domain_contact_singletons_and_clipping() -> Result {
    let upper = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    let lower = SetImage::Partial(PartialRange::AtMost(D::ZERO));
    let entire = SetImage::Partial(PartialRange::Entire);
    for x in pair(-D::ONE, D::ZERO)? {
        assert_eq!(x.erf_inv_at(8)?, lower);
        assert_eq!(x.erfc_inv_at(8)?, SetImage::Undefined);
    }
    for x in pair(D::ZERO, D::ONE)? {
        assert_eq!(x.erf_inv_at(8)?, upper);
        assert_eq!(x.erfc_inv_at(8)?, upper);
    }
    for x in pair(D::ONE, D::from(3))? {
        assert_eq!(x.erf_inv_at(8)?, SetImage::Undefined);
        assert_eq!(x.erfc_inv_at(8)?, lower);
    }
    for x in pair(D::from(-3), D::from(2))? {
        assert_eq!(x.erf_inv_at(8)?, entire);
        assert_eq!(x.erfc_inv_at(8)?, entire);
    }
    for x in [-D::ONE, D::ONE] {
        assert_eq!(point(x)?.erf_inv_at(8)?, SetImage::Undefined);
    }
    for x in [-D::ZERO, D::ZERO, D::from(2)] {
        assert_eq!(point(x)?.erfc_inv_at(8)?, SetImage::Undefined);
    }
    assert_eq!(RealSet::Empty.erf_inv_at(1)?, SetImage::Empty);
    Ok(())
}

#[test]
fn opposite_zero_endpoints_preserve_both_sides_of_the_angle_cut() -> Result {
    let x = RealSet::from(Bounds::new(-D::ZERO, D::ZERO)?);
    let y = defined(x.erf_inv_at(8)?)?;
    let (lo, hi) = y.as_bounds();
    assert!(lo.total_cmp(&-D::ZERO).is_eq());
    assert!(hi.total_cmp(&D::ZERO).is_eq());
    let angles = defined(RealSet::from(y).atan2_at(&point(-D::ONE)?, 8)?)?;
    assert!(angles.as_bounds().0 < &D::from(-3));
    assert!(angles.as_bounds().1 > &D::from(3));
    Ok(())
}

#[test]
fn tiny_center_offsets_and_signed_zero() -> Result {
    for zero in [-D::ZERO, D::ZERO] {
        let z = defined(ball(zero.clone(), D::ZERO)?.erf_inv_at(8)?)?;
        let (a, b) = z.as_bounds();
        assert!(a.total_cmp(&zero).is_eq() && b.total_cmp(&zero).is_eq());
    }
    let mut exact = Context::UNLIMITED;
    let tiny = D::new(1, 5000);
    let above = exact.add(&D::ONE, &tiny);
    let below = exact.sub(&D::ONE, &tiny);
    let y = defined(point(tiny.clone())?.erf_inv_at(10)?)?;
    let low = D::new(8862269254, 5010);
    let high = D::new(8862269255, 5010);
    assert_eq!(y, Bounds::new(low, high.clone())?);
    for x in pair(below, above)? {
        assert_eq!(
            defined(x.erfc_inv_at(10)?)?,
            Bounds::new(-&high, high.clone())?
        );
    }
    let x = point("1e-1000000000000000400".parse()?)?;
    let mut out = Context::new(10)?;
    let first = out.next_plus(&D::ZERO);
    assert_eq!(defined(x.erf_inv_at(10)?)?, Bounds::new(D::ZERO, first)?);
    Ok(())
}

#[test]
fn finite_tail_limits_and_projected_poles() -> Result {
    let mut exact = Context::UNLIMITED;
    let gap = D::new(1, 160);
    let near = exact.sub(&D::ONE, &gap);
    let [a, b] = pair(D::ZERO, near)?;
    let expected = defined(a.erf_inv_at(8)?)?;
    assert_eq!(defined(b.erf_inv_at(8)?)?, expected);
    assert!(expected.as_bounds().1 > &D::from(16));
    let lost = exact.sub(&D::ONE, &D::new(1, 8300));
    let [a, b] = pair(D::ZERO, lost)?;
    assert_eq!(a.erf_inv_at(8), Err(RealError::Limit));
    assert_eq!(b.erf_inv_at(8), Err(RealError::Unresolved));
    let tiny = point(D::new(1, 892))?;
    assert_eq!(tiny.erfc_inv_at(8), Err(RealError::Limit));
    for p in [0, 129, usize::MAX] {
        assert_eq!(a.erf_inv_at(p), Err(RealError::Limit));
        assert_eq!(a.erfc_inv_at(p), Err(RealError::Limit));
    }
    Ok(())
}
