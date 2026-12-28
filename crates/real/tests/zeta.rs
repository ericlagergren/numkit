//! Measured Riemann zeta across finite windows, pole contacts and gaps.

use numkit::{Ball, Context, Decimal as D};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn interval(a: D, b: D) -> Result<RealSet> {
    Ok(Bounds::new(a, b)?.into())
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

#[test]
fn finite_windows_match_arb() -> Result {
    let mut count = 0;
    for row in include_str!("zeta_ranges.txt").lines() {
        let [a, b, lo, hi]: [D; 4] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected four columns")?;
        let p = if a == D::from(2) { 128 } else { 34 };
        let input = interval(a, b)?;
        let expected = Bounds::new(lo, hi)?.round_with(&mut Context::new(p)?)?;
        assert_eq!(defined(input.zeta_at(p)?)?, expected);
        count += 1;
    }
    assert_eq!(count, 9);
    Ok(())
}

#[test]
fn singleton_mpmath_values() -> Result {
    let mut count = 0;
    for row in include_str!("../../numkit/tests/riemann_zeta.txt").lines() {
        let (x, y) = row.split_once(' ').ok_or("expected two columns")?;
        let x: D = x.parse()?;
        if x < D::ZERO {
            continue;
        }
        let got = defined(ball(x, D::ZERO)?.zeta_at(16)?)?;
        assert!(got.contains(y.parse()?));
        count += 1;
    }
    assert_eq!(count, 21);
    Ok(())
}

#[test]
fn exact_pole_and_both_unbounded_sides() -> Result {
    let one = D::ONE;
    let two = D::from(2);
    let half = D::new(5, 1);
    let low = -&half;
    let high = D::new(1644934, 6);
    let point = interval(one.clone(), one.clone())?;
    assert_eq!(point.zeta_at(7)?, SetImage::Undefined);
    assert_eq!(ball(one.clone(), D::ZERO)?.zeta_at(7)?, SetImage::Undefined);
    let left = SetImage::Partial(PartialRange::AtMost(low.clone()));
    let right = SetImage::Partial(PartialRange::AtLeast(high.clone()));
    assert_eq!(interval(D::ZERO, one.clone())?.zeta_at(7)?, left);
    assert_eq!(ball(half.clone(), half.clone())?.zeta_at(7)?, left);
    assert_eq!(interval(one.clone(), two.clone())?.zeta_at(7)?, right);
    assert_eq!(ball(D::new(15, 1), half)?.zeta_at(7)?, right);
    let split = SetImage::Partial(PartialRange::Split {
        left_upper: low,
        right_lower: high,
    });
    assert_eq!(interval(D::ZERO, two)?.zeta_at(7)?, split);
    assert_eq!(ball(one.clone(), one)?.zeta_at(7)?, split);
    Ok(())
}

#[test]
fn retain_tiny_finite_gaps_before_and_after_the_pole() -> Result {
    let mut exact = Context::UNLIMITED;
    let delta = D::new(1, 5000);
    let magnitude = D::new(1, -5000);
    let mut out = Context::new(12)?;
    // ζ(s) − 1/(s−1) lies strictly between zero and one.
    for (offset, leading) in [(-&delta, -&magnitude), (delta.clone(), magnitude.clone())] {
        let nearest = exact.add(&D::ONE, &offset);
        let upper = out.next_plus(&leading);
        let point = interval(nearest.clone(), nearest.clone())?;
        assert_eq!(defined(point.zeta_at(12)?)?, Bounds::new(leading, upper)?);
        let center = exact.add(&nearest, &offset);
        let far = exact.add(&center, &offset);
        let bounds = if offset < D::ZERO {
            interval(far, nearest)?
        } else {
            interval(nearest, far)?
        };
        let measured = ball(center, delta.clone())?;
        assert_eq!(
            defined(measured.zeta_at(12)?)?,
            defined(bounds.zeta_at(12)?)?
        );
    }
    let crossing = ball(D::ONE, delta)?;
    let split = PartialRange::Split {
        left_upper: out.next_plus(&-&magnitude),
        right_lower: magnitude,
    };
    assert_eq!(crossing.zeta_at(12)?, SetImage::Partial(split));
    Ok(())
}

#[test]
fn projection_is_not_membership() -> Result {
    let mut exact = Context::UNLIMITED;
    let radius = exact.sub(&D::new(5, 1), &D::new(1, 8500));
    for center in [D::new(5, 1), D::new(15, 1)] {
        let x = ball(center, radius.clone())?;
        assert_eq!(x.zeta_at(16), Err(RealError::Unresolved));
    }
    assert_eq!(RealSet::Empty.zeta_at(1)?, SetImage::Empty);
    let broad = interval(-D::ONE, D::from(2))?;
    let negative = ball(D::ONE, D::new(11, 1))?;
    for x in [broad, negative] {
        assert_eq!(x.zeta_at(16), Err(RealError::Limit));
    }
    let x = interval(D::ZERO, D::ONE)?;
    for p in [0, 129, usize::MAX] {
        assert_eq!(x.zeta_at(p), Err(RealError::Limit));
    }
    Ok(())
}
