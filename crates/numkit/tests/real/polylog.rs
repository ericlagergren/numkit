//! Independent real polylogarithm bounds and exact contacts with the cut.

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
fn arb_bounds_and_mixed_measurements() -> Result {
    let mut count = 0;
    for line in include_str!("../polylog.txt").lines() {
        let (s, row) = line.split_once(' ').ok_or("order")?;
        let s: u32 = s.parse()?;
        let [x, lo, hi]: [D; 3] = row
            .split_whitespace()
            .map(str::parse)
            .collect::<core::result::Result<Vec<_>, _>>()?
            .try_into()
            .map_err(|_| "reference")?;
        let p = if x == D::ONE || s == 64 { 128 } else { 40 };
        let target = Bounds::new(lo, hi)?;
        let point = interval(x.clone(), x.clone())?;
        let y = defined(point.polylog_at(s, p)?)?;
        assert_eq!(y, target.round_with(&mut Context::new(p)?)?, "{line}");
        if x.abs() <= D::ONE {
            let mixed = if s == 1 {
                interval(-D::ONE, x)?
            } else {
                ball(D::ZERO, D::ONE)?
            };
            assert!(defined(mixed.polylog_at(s, 16)?)?.encloses(target));
        }
        count += 1;
    }
    assert_eq!(count, 29);
    Ok(())
}

#[test]
fn logarithmic_pole_and_closed_zeta_endpoint() -> Result {
    let at_one = ball(D::ONE, D::ZERO)?;
    let left = ball(D::new(5, 1), D::new(5, 1))?;
    let right = ball(D::new(15, 1), D::new(5, 1))?;
    let both = ball(D::ONE, D::ONE)?;
    let ray = SetImage::Partial(PartialRange::AtLeast(D::ZERO));
    assert_eq!(at_one.polylog_at(1, 12)?, SetImage::Undefined);
    assert_eq!(right.polylog_at(1, 12)?, SetImage::Undefined);
    assert_eq!(left.polylog_at(1, 12)?, ray);
    assert_eq!(both.polylog_at(1, 12)?, ray);
    for s in [2, 3, 64] {
        let zeta = defined(at_one.polylog_at(s, 20)?)?;
        let range = defined(left.polylog_at(s, 20)?)?;
        assert_eq!(range.as_bounds().0, &D::ZERO);
        assert_eq!(range.as_bounds().1, zeta.as_bounds().1);
        assert_eq!(
            right.polylog_at(s, 20)?,
            SetImage::Partial(PartialRange::Bounded(zeta))
        );
        assert_eq!(
            both.polylog_at(s, 20)?,
            SetImage::Partial(PartialRange::Bounded(range))
        );
    }
    Ok(())
}

#[test]
fn sharp_contacts_and_hidden_gaps() -> Result {
    let mut exact = Context::UNLIMITED;
    let tiny = D::new(1, 5000);
    let below = exact.sub(&D::ONE, &tiny);
    let above = exact.add(&D::ONE, &tiny);
    let mut work = Context::new(80)?;
    let log_ten = work.ln_10();
    let value = work.mul(&D::from(5000), &log_ten);
    let mut down = Context::new(24)?.with_rounding(Rounding::Floor);
    let mut up = down.with_rounding(Rounding::Ceiling);
    let clipped = ball(D::ONE, tiny.clone())?;
    let ray = SetImage::Partial(PartialRange::AtLeast(down.round(&value)));
    assert_eq!(clipped.polylog_at(1, 24)?, ray);
    let miss = ball(above.clone(), D::new(1, 5001))?;
    assert_eq!(miss.polylog_at(1, 24)?, SetImage::Undefined);
    assert_eq!(miss.polylog_at(2, 24)?, SetImage::Undefined);
    let finite = ball(exact.sub(&below, &tiny), tiny)?;
    let y = defined(finite.polylog_at(1, 24)?)?;
    assert_eq!(y.as_bounds().1, &up.round(&value));
    assert_eq!(
        defined(interval(below, D::ONE)?.polylog_at(2, 24)?)?
            .as_bounds()
            .0,
        &"1.64493406684822643647241".parse::<D>()?
    );
    let beyond = interval(D::ONE, above)?;
    assert!(matches!(
        beyond.polylog_at(2, 16)?,
        SetImage::Partial(PartialRange::Bounded(_))
    ));
    let r = exact.sub(&D::new(5, 1), &D::new(1, 8500));
    let close = ball(D::new(5, 1), r)?;
    assert_eq!(close.polylog_at(1, 20), Err(RealError::Unresolved));
    assert!(matches!(close.polylog_at(2, 20)?, SetImage::Defined(_)));
    Ok(())
}

#[test]
fn clipped_overflow_tiny_inputs_and_limits() -> Result {
    let huge: D = "1e1000000000000000001".parse()?;
    let crossing = interval(D::ZERO, huge.clone())?;
    let same = ball(huge.clone(), huge)?;
    for s in [1, 2, 64] {
        assert_eq!(crossing.polylog_at(s, 10)?, same.polylog_at(s, 10)?);
        assert_eq!(RealSet::Empty.polylog_at(s, 1)?, SetImage::Empty);
        let mut cx = Context::new(20)?;
        let tiny: D = "1e-999999999999999999".parse()?;
        for x in [-&tiny, tiny] {
            let point = ball(x.clone(), D::ZERO)?;
            let next = cx.next_plus(&x);
            assert_eq!(defined(point.polylog_at(s, 20)?)?, Bounds::new(x, next)?);
        }
    }
    let low = ball(-D::ONE, D::new(1, 320))?;
    for s in [1, 2] {
        assert!(matches!(low.polylog_at(s, 20)?, SetImage::Defined(_)));
    }
    assert_eq!(low.polylog_at(3, 20), Err(RealError::Limit));
    for s in [0, 65, u32::MAX] {
        assert_eq!(crossing.polylog_at(s, 16), Err(RealError::Limit));
    }
    for p in [0, 129, usize::MAX] {
        assert_eq!(crossing.polylog_at(2, p), Err(RealError::Limit));
    }
    let hard: D = format!("0.{}e-500", "9".repeat(400)).parse()?;
    // Li₂(x) = x + x²/4 + … lies strictly below 10⁻⁵⁰⁰.
    let mut cx = Context::new(20)?;
    let ceiling = D::new(1, 500);
    let expected = Bounds::new(cx.next_minus(&ceiling), ceiling)?;
    assert_eq!(defined(ball(hard, D::ZERO)?.polylog_at(2, 20)?)?, expected);
    Ok(())
}
