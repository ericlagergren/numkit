//! Exponential integral point references, signed ranges and exact support.

use numkit::{
    Ball, Context, Decimal as D, Rounding,
    real::{Bounds, DecimalSet as RealSet, PartialRange, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;

fn defined(image: SetImage) -> Result<Bounds> {
    match image {
        SetImage::Defined(y) => Ok(y),
        other => Err(format!("expected full domain, got {other:?}").into()),
    }
}

fn interval(lo: D, hi: D) -> Result<RealSet> {
    Ok(Bounds::new(lo, hi)?.into())
}

fn ball(center: D, radius: D) -> Result<RealSet> {
    Ok(Ball::new(center, radius)?.into())
}

#[test]
fn arb_bounds_through_the_argument_limit() -> Result {
    let mut count = 0;
    let mut roots = 0;
    for line in include_str!("../exp_integrals.txt").lines() {
        let (name, row) = line.split_once(' ').ok_or("kind")?;
        let [x, low, high]: [D; 3] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "reference")?;
        let p = if x.abs() >= D::from(128) { 256 } else { 40 };
        let positive = x > D::ZERO;
        let input = interval(x.clone(), x)?;
        let y = if name == "ei" {
            input.ei_at(p)?
        } else {
            input.expint_at(name.parse()?, p)?
        };
        let got = defined(y)?;
        let target = Bounds::new(low, high)?.round_with(&mut Context::new(p)?)?;
        assert_eq!(got, target, "{line}");
        if name == "ei" && positive && target.as_bounds().0.adjusted() < -100 {
            assert!(!got.contains_zero());
            roots += 1;
        }
        count += 1;
    }
    assert_eq!((count, roots), (56, 2));
    Ok(())
}

#[test]
fn large_positive_balls_and_overflow() -> Result {
    let p = 40;
    let wide = ball(D::from(480), D::from(224))?;
    assert_eq!(
        wide.ei_at(p)?,
        interval(D::from(256), D::from(704))?.ei_at(p)?
    );
    let touch = ball(D::from(256), D::from(256))?;
    let upper = Context::new(p)?
        .with_rounding(Rounding::Ceiling)
        .ei(&D::from(512));
    assert_eq!(
        touch.ei_at(p)?,
        SetImage::Partial(PartialRange::AtMost(upper))
    );
    let huge: D = "1e999999999999999999".parse()?;
    for input in [
        interval(D::ONE, D::from(3_000_000_000_000_000_000i64))?,
        ball(huge.clone(), D::ONE)?,
        ball(D::ONE, huge)?,
    ] {
        assert_eq!(input.ei_at(p), Err(RealError::Limit));
    }
    Ok(())
}

#[test]
fn decaying_ranges_and_reflection() -> Result {
    let positive = ball(D::from(256), D::from(128))?;
    let negative = ball(D::from(-256), D::from(128))?;
    assert_eq!(
        defined(negative.ei_at(40)?)?,
        defined(positive.expint_at(1, 40)?)?.try_neg()?
    );
    let partial = interval(-D::ONE, D::from(256))?;
    let lower = Context::new(40)?
        .with_rounding(Rounding::Floor)
        .expint(64, &D::from(256));
    let upper = Context::new(40)?
        .with_rounding(Rounding::Ceiling)
        .div(&D::ONE, &D::from(63));
    assert_eq!(
        partial.expint_at(64, 40)?,
        SetImage::Partial(PartialRange::Bounded(Bounds::new(lower, upper)?))
    );
    let huge: D = "1e999999999999999999".parse()?;
    let ray = ball(-&huge, huge)?;
    assert_eq!(
        ray.ei_at(40)?,
        SetImage::Partial(PartialRange::AtMost(-D::ZERO))
    );
    Ok(())
}

#[test]
fn both_possible_maxima_across_zero() -> Result {
    let zero = interval(D::ZERO, D::ZERO)?;
    assert_eq!(zero.ei_at(12)?, SetImage::Undefined);
    let left = interval(-D::ONE, D::ZERO)?;
    let right = interval(D::ZERO, D::ONE)?;
    let high_left = SetImage::Partial(PartialRange::AtMost("-0.219383934395".parse()?));
    let high_right = SetImage::Partial(PartialRange::AtMost("1.89511781636".parse()?));
    assert_eq!(left.ei_at(12)?, high_left);
    assert_eq!(right.ei_at(12)?, high_right);
    assert_eq!(interval(-D::ONE, D::new(1, 2))?.ei_at(12)?, high_left);
    assert_eq!(ball(D::ZERO, D::ONE)?.ei_at(12)?, high_right);
    let positive = interval(D::new(25, 2), D::from(2))?;
    let negative = interval(D::from(-2), D::new(-25, 2))?;
    let y = defined(positive.ei_at(16)?)?;
    assert!(y.contains_zero());
    assert_eq!(
        defined(negative.ei_at(16)?)?,
        defined(positive.expint_at(1, 16)?)?.try_neg()?
    );
    Ok(())
}

#[test]
fn open_and_closed_zero_with_exact_clipping() -> Result {
    let touching = ball(-D::ONE, D::ONE)?;
    let nonnegative = ball(D::ONE, D::ONE)?;
    let zero = ball(D::ZERO, D::ZERO)?;
    let huge: D = "1e1000000000000000001".parse()?;
    let clipped = interval(-&huge, D::from(2))?;
    let hidden = ball(-&huge, huge)?;
    for n in [0, 1] {
        for invalid in [&touching, &hidden, &zero] {
            assert_eq!(invalid.expint_at(n, 14)?, SetImage::Undefined);
        }
        let ray = nonnegative.expint_at(n, 14)?;
        assert!(matches!(ray, SetImage::Partial(PartialRange::AtLeast(_))));
        assert_eq!(clipped.expint_at(n, 14)?, ray);
    }
    for n in [2, 3, 4, 64] {
        let cx = Context::new(24)?;
        let divisor = D::from(n - 1);
        let limit = Bounds::new(
            cx.with_rounding(Rounding::Floor).div(&D::ONE, &divisor),
            cx.with_rounding(Rounding::Ceiling).div(&D::ONE, &divisor),
        )?;
        assert_eq!(defined(zero.expint_at(n, 24)?)?, limit);
        let partial = SetImage::Partial(PartialRange::Bounded(limit.clone()));
        assert_eq!(touching.expint_at(n, 24)?, partial);
        assert_eq!(hidden.expint_at(n, 24)?, partial);
        let y = defined(nonnegative.expint_at(n, 24)?)?;
        assert_eq!(y.as_bounds().1, limit.as_bounds().1);
        assert_eq!(
            clipped.expint_at(n, 24)?,
            SetImage::Partial(PartialRange::Bounded(y))
        );
    }
    Ok(())
}

#[test]
fn gaps_underflow_and_limits() -> Result {
    let mut exact = Context::UNLIMITED;
    let gap = D::new(1, 220);
    let just = ball(D::ONE, exact.sub(&D::ONE, &gap))?;
    let small = defined(just.ei_at(16)?)?;
    assert!(small.as_bounds().0 < &D::from(-500));
    assert!(defined(just.expint_at(1, 16)?)?.as_bounds().1 > &D::from(500));
    let sliver = ball(-D::ONE, exact.add(&D::ONE, &gap))?;
    assert!(
        matches!(sliver.expint_at(1, 16)?, SetImage::Partial(PartialRange::AtLeast(y)) if y > D::from(500))
    );
    let rounded = ball(
        "2e-1000000000000000200".parse()?,
        "1e-1000000000000000200".parse()?,
    )?;
    assert_eq!(rounded.ei_at(16), Err(RealError::Unresolved));
    assert_eq!(rounded.expint_at(1, 16), Err(RealError::Unresolved));
    let edge = ball(D::from(128), D::new(1, 320))?;
    assert!(defined(edge.ei_at(1)?)?.contains(Context::new(40)?.ei(&D::from(128))));
    let negative = ball(D::from(-128), D::new(1, 320))?;
    assert!(defined(negative.ei_at(1)?)?.contains(Context::new(40)?.ei(&D::from(-128))));
    assert!(defined(edge.expint_at(2, 1)?)?.contains(Context::new(40)?.expint(2, &D::from(128))));
    let hard: D = format!("0.{}e-900", "9".repeat(800)).parse()?;
    let lo = D::new(1, -900);
    let hi = Context::new(20)?.next_plus(&lo);
    assert_eq!(
        defined(ball(hard, D::ZERO)?.expint_at(0, 20)?)?,
        Bounds::new(lo, hi)?
    );
    assert_eq!(RealSet::Empty.ei_at(8)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.expint_at(64, 8)?, SetImage::Empty);
    let one = ball(D::ONE, D::ZERO)?;
    for (n, lo) in [(65, D::new(56583242, 10)), (u32::MAX, D::new(85653607, 18))] {
        let hi = Context::new(8)?.next_plus(&lo);
        assert_eq!(defined(one.expint_at(n, 8)?)?, Bounds::new(lo, hi)?);
    }
    let remote = ball(D::from(129), D::ZERO)?;
    let lo = D::new(22031900, 73);
    let hi = Context::new(8)?.next_plus(&lo);
    assert_eq!(
        defined(remote.expint_at(u32::MAX, 8)?)?,
        Bounds::new(lo, hi)?
    );
    for p in [0, usize::MAX] {
        assert_eq!(just.ei_at(p), Err(RealError::Limit));
        assert_eq!(just.expint_at(2, p), Err(RealError::Limit));
    }
    Ok(())
}
