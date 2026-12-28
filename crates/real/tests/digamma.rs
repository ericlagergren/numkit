//! Digamma between nonpositive integer poles and across their rays.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(x: &RealSet, p: usize) -> Result<Bounds> {
    match x.digamma_at(p)? {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

fn pair(lo: D, hi: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let mid = exact.add(&lo, &hi);
    let span = exact.sub(&hi, &lo);
    let c = exact.div(&mid, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([Bounds::new(lo, hi)?.into(), ball(c, r)?])
}

#[test]
fn arb_ranges_on_both_sides_of_poles() -> Result {
    let mut count = 0;
    for line in include_str!("digamma_ranges.txt").lines() {
        let [a, b, low, high]: [D; 4] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected four columns")?;
        let p = if a == D::from(1000) { 128 } else { 36 };
        let reference = Bounds::new(low, high)?.round_with(&mut Context::new(p)?)?;
        for x in pair(a, b)? {
            assert_eq!(defined(&x, p)?, reference);
            count += 1;
        }
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn mpfr_points_include_the_two_nearest_zeros() -> Result {
    let mut count = 0;
    for line in include_str!("../../numkit/tests/digamma.txt").lines() {
        let (a, y) = line.split_once(' ').ok_or("missing digamma value")?;
        let x: D = a.parse()?;
        let arg = ball(x.clone(), D::ZERO)?;
        if x < D::from(-64) {
            assert_eq!(arg.digamma_at(34), Err(RealError::Limit));
        } else {
            let value = defined(&arg, 34)?;
            assert!(value.contains(y.parse()?));
            assert!(!value.contains_zero());
            count += 1;
        }
    }
    assert_eq!(count, 22);
    Ok(())
}

#[test]
fn all_poles_are_excluded_and_one_sided_rays_point_outward() -> Result {
    for k in 0..=64 {
        let pole = D::from(-k);
        for x in pair(pole.clone(), pole)? {
            assert_eq!(x.digamma_at(5)?, SetImage::Undefined);
        }
    }
    assert_eq!(ball(-D::ZERO, D::ZERO)?.digamma_at(5)?, SetImage::Undefined);
    for x in pair(D::new(-15, 1), -D::ONE)? {
        let lo = D::new(70315, 5);
        assert_eq!(
            x.digamma_at(5)?,
            SetImage::Partial(PartialRange::AtLeast(lo))
        );
    }
    for x in pair(-D::ONE, D::new(-5, 1))? {
        let hi = D::new(36490, 6);
        assert_eq!(
            x.digamma_at(5)?,
            SetImage::Partial(PartialRange::AtMost(hi))
        );
    }
    Ok(())
}

#[test]
fn split_touch_overlap_and_whole_branches() -> Result {
    for x in pair(D::new(-5, 1), D::new(5, 1))? {
        let split = PartialRange::Split {
            left_upper: D::new(-19635, 4),
            right_lower: D::new(36489, 6),
        };
        assert_eq!(x.digamma_at(5)?, SetImage::Partial(split));
    }
    // ψ(−1/2) = ψ(3/2), so these rays meet. Increasing the
    // upper endpoint gives an overlap even before rounding.
    for (lo, hi) in [
        (D::new(-5, 1), D::new(15, 1)),
        (D::new(-5, 1), D::from(2)),
        (-D::ONE, D::ZERO),
        (D::from(-64), D::from(-63)),
    ] {
        for x in pair(lo, hi)? {
            assert_eq!(x.digamma_at(18)?, SetImage::Partial(PartialRange::Entire));
        }
    }
    Ok(())
}

#[test]
fn exact_displacements_and_projection_exhaustion() -> Result {
    let mut exact = Context::UNLIMITED;
    let mut cx = Context::new(18)?;
    let pole = D::from(-8);
    let tiny = D::new(1, 5000);
    let huge = D::new(1, -5000);
    let right = exact.add(&pole, &tiny);
    let left = exact.sub(&pole, &tiny);
    for (x, expected) in [(left.clone(), huge.clone()), (right.clone(), -&huge)] {
        let point = defined(&ball(x, D::ZERO)?, 18)?;
        assert_eq!(point.as_bounds().0, &expected);
        assert_eq!(point.as_bounds().1, &cx.next_plus(&expected));
    }
    for x in pair(right.clone(), D::new(-75, 1))? {
        assert_eq!(defined(&x, 18)?.as_bounds().0, &-&huge);
    }
    for x in pair(left, right)? {
        let SetImage::Partial(PartialRange::Split {
            left_upper,
            right_lower,
        }) = x.digamma_at(18)?
        else {
            return Err("expected a resolved gap".into());
        };
        assert_eq!(left_upper, cx.next_plus(&-&huge));
        assert_eq!(right_lower, huge);
    }
    // Projection appears to include a second pole at −1. The
    // original interval retains its exact endpoint at any precision.
    let edge = exact.add(&-D::ONE, &D::new(1, 8300));
    let [interval, projected] = pair(edge, D::new(5, 1))?;
    assert!(matches!(interval.digamma_at(12)?, SetImage::Partial(_)));
    assert_eq!(projected.digamma_at(12), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn extreme_arguments_and_work_limits() -> Result {
    assert_eq!(RealSet::Empty.digamma_at(1)?, SetImage::Empty);
    let large = ball("1e999999999999999999".parse()?, D::ZERO)?;
    let y = defined(&large, 8)?;
    assert!(y.contains("2.302585093e18".parse()?));
    let overflow = ball("1e-1000000000000000400".parse()?, D::ZERO)?;
    assert_eq!(overflow.digamma_at(8), Err(RealError::Limit));
    let outside = ball(D::from(-64), D::new(1, 1000))?;
    assert_eq!(outside.digamma_at(12), Err(RealError::Limit));
    for p in [0, 129, usize::MAX] {
        assert_eq!(large.digamma_at(p), Err(RealError::Limit));
    }
    Ok(())
}
