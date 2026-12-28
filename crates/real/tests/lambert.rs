//! Independent branch windows, exact clipping and the open zero.

use numkit::{Ball, Context, Decimal as D, Rounding};
use numkit_real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Evaluate = fn(&RealSet, usize) -> core::result::Result<SetImage, RealError>;
const BOTH: [Evaluate; 2] = [RealSet::lambert_w0_at, RealSet::lambert_wm1_at];

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn interval(lo: D, hi: D) -> Result<RealSet> {
    Ok(Bounds::new(lo, hi)?.into())
}

fn ball(c: D, r: D) -> Result<RealSet> {
    Ok(Ball::new(c, r)?.into())
}

// Express exactly the same input in both representations.
fn pair(lo: D, hi: D) -> Result<[RealSet; 2]> {
    let mut exact = Context::UNLIMITED;
    let mid = exact.add(&lo, &hi);
    let span = exact.sub(&hi, &lo);
    let c = exact.div(&mid, &D::from(2));
    let r = exact.div(&span, &D::from(2));
    Ok([interval(lo, hi)?, ball(c, r)?])
}

#[test]
fn arb_windows_on_both_branches() -> Result {
    let mut count = 0;
    for line in include_str!("lambert_w_ranges.txt").lines() {
        let [lo, hi, al, ah, bl, bh]: [D; 6] = line
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "expected six columns")?;
        let mut out = Context::new(68)?;
        let a = Bounds::new(al, ah)?.round_with(&mut out)?;
        let b = Bounds::new(bl, bh)?.round_with(&mut out)?;
        for x in pair(lo, hi)? {
            assert_eq!(defined(x.lambert_w0_at(68)?)?, a);
            assert_eq!(defined(x.lambert_wm1_at(68)?)?, b);
            count += 2;
        }
    }
    assert_eq!(count, 20);
    Ok(())
}

#[test]
fn mpmath_points_and_extreme_exponents() -> Result {
    let mut count = 0;
    for line in include_str!("../../numkit/tests/lambert_w.txt").lines() {
        let mut fields = line.split_whitespace();
        let lower = fields.next().ok_or("branch")? == "-1";
        let x: D = fields.next().ok_or("argument")?.parse()?;
        let y: D = fields.next().ok_or("reference")?.parse()?;
        let input = ball(x, D::ZERO)?;
        let value = if lower {
            input.lambert_wm1_at(34)?
        } else {
            input.lambert_w0_at(34)?
        };
        assert!(defined(value)?.contains(y));
        count += 1;
    }
    assert_eq!(count, 29);
    Ok(())
}

#[test]
fn cut_neighbours_and_clipped_stationary_value() -> Result {
    let mut exact = Context::UNLIMITED;
    let inside: D = include_str!("lambert_w_ranges.txt")
        .split_whitespace()
        .next()
        .ok_or("first value")?
        .parse()?;
    let outside = exact.sub(&inside, &D::new(1, 100));
    let miss = interval(-D::ONE, outside.clone())?;
    for evaluate in BOTH {
        assert_eq!(evaluate(&miss, 24)?, SetImage::Undefined);
    }
    for x in pair(outside, inside)? {
        let SetImage::Partial(PartialRange::Bounded(a)) = x.lambert_w0_at(68)? else {
            return Err("expected clipped principal branch".into());
        };
        let SetImage::Partial(PartialRange::Bounded(b)) = x.lambert_wm1_at(68)? else {
            return Err("expected clipped lower branch".into());
        };
        assert_eq!(a.as_bounds().0, &-D::ONE);
        assert!(a.as_bounds().1 > &-D::ONE);
        assert_eq!(b.as_bounds().1, &-D::ONE);
        assert!(b.as_bounds().0 < &-D::ONE);
    }
    Ok(())
}

#[test]
fn open_zero_and_both_clips() -> Result {
    let single = interval(-D::ZERO, D::ZERO)?;
    assert_eq!(single.lambert_wm1_at(12)?, SetImage::Undefined);
    assert_eq!(
        defined(single.lambert_w0_at(12)?)?,
        Bounds::singleton(D::ZERO)?
    );
    let nonnegative = ball(D::ONE, D::ONE)?;
    assert_eq!(nonnegative.lambert_wm1_at(12)?, SetImage::Undefined);
    let touching = ball(D::new(-5, 2), D::new(5, 2))?;
    let expected = SetImage::Partial(PartialRange::AtMost("-3.57715206395".parse()?));
    assert_eq!(touching.lambert_wm1_at(12)?, expected);
    let crossing = interval(D::new(-1, 1), D::ONE)?;
    assert_eq!(crossing.lambert_wm1_at(12)?, expected);
    let huge: D = "1e1000000000000000001".parse()?;
    let wide = ball(D::ZERO, huge.clone())?;
    let ray = SetImage::Partial(PartialRange::AtMost(-D::ONE));
    assert_eq!(wide.lambert_wm1_at(12)?, ray);
    let ends = interval(-huge, D::ZERO)?;
    let clipped = Bounds::new(-D::ONE, D::ZERO)?;
    assert_eq!(
        ends.lambert_w0_at(12)?,
        SetImage::Partial(PartialRange::Bounded(clipped))
    );
    Ok(())
}

#[test]
fn projection_refines_without_assigning_a_false_pole() -> Result {
    let inside = ball(
        "-2e-1000000000000000200".parse()?,
        "1e-1000000000000000200".parse()?,
    )?;
    let y = defined(inside.lambert_wm1_at(16)?)?;
    assert!(y.as_bounds().1 < &"-2e18".parse::<D>()?);
    let beyond = ball(
        "-2e-1000000000000003000".parse()?,
        "1e-1000000000000003000".parse()?,
    )?;
    assert_eq!(beyond.lambert_wm1_at(16), Err(RealError::Unresolved));
    let zero = ball(D::ZERO, D::ZERO)?;
    assert!(matches!(zero.lambert_w0_at(512)?, SetImage::Defined(_)));
    for evaluate in BOTH {
        assert_eq!(evaluate(&RealSet::Empty, 1)?, SetImage::Empty);
        for p in [0, 513, usize::MAX] {
            assert_eq!(evaluate(&zero, p), Err(RealError::Limit));
        }
    }
    Ok(())
}

#[test]
fn inverse_inequalities_at_maximum_precision() -> Result {
    let x = D::new(-125, 3);
    let arg = ball(x.clone(), D::ZERO)?;
    let mut cx = Context::new(550)?;
    let mut inverse = |t: &D| -> Result<Bounds> {
        let w = Bounds::singleton(t.clone())?;
        let e = w.exp_with(&mut cx)?;
        Ok(w.mul_with(&e, &mut cx)?)
    };
    for (lower, evaluate) in [false, true].into_iter().zip(BOTH) {
        let y = defined(evaluate(&arg, 512)?)?;
        let (lo, hi) = y.as_bounds();
        let (left, right) = if lower { (hi, lo) } else { (lo, hi) };
        assert!(inverse(left)?.as_bounds().1 <= &x);
        assert!(inverse(right)?.as_bounds().0 >= &x);
    }
    Ok(())
}

#[test]
fn domain_and_scalar_exhaustion_are_distinct() -> Result {
    // Rounded toward the interior of the branch. The first gap
    // exceeds the scalar solver's half-precision threshold. The second
    // cannot be separated from the branch point at the comparison cap.
    for (digits, expected) in [(1100, RealError::Limit), (2100, RealError::Unresolved)] {
        let mut down = Context::new(digits)?.with_rounding(Rounding::Floor);
        let arg = -down.exp_certified_with_limit(&-D::ONE, 4096);
        let x = ball(arg, D::ZERO)?;
        assert_eq!(x.lambert_w0_at(16), Err(expected));
    }
    Ok(())
}
