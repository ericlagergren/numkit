//! Directed Si/Ci point references, all-turn ranges and domain contacts.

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

fn decimal(row: &mut core::str::SplitWhitespace<'_>) -> Result<D> {
    Ok(row.next().ok_or("missing value")?.parse()?)
}

#[test]
fn directed_arb_points_and_neighbours_of_ci_zero() -> Result {
    let mut count = 0;
    let mut roots = 0;
    for line in include_str!("../trig_integrals.txt").lines() {
        let mut row = line.split_whitespace();
        let x = decimal(&mut row)?;
        let si = Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?;
        let ci = Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?;
        assert_eq!(row.next(), None);
        let near = ci.as_bounds().0.adjusted() < -100;
        let p = if near {
            128
        } else if x == D::from(128) {
            256
        } else {
            34
        };
        // The scalar references extend past the measured domain.
        let outside = x.abs() > D::from(128);
        let input = RealSet::from(Bounds::singleton(x)?);
        if outside {
            assert_eq!(input.si_at(p), Err(RealError::Limit));
            assert_eq!(input.ci_at(p), Err(RealError::Limit));
            count += 2;
            continue;
        }
        for (target, got) in [(si, input.si_at(p)?), (ci, input.ci_at(p)?)] {
            let y = defined(got)?;
            assert!(y.encloses(target.clone()), "{input:?} at p={p}");
            if near && y.as_bounds().0.adjusted() < -100 {
                assert!(!y.contains_zero());
                roots += 1;
            }
            let mut cx = Context::new(p)?;
            let scale = target.as_bounds().0.abs();
            let tol = cx.mul(&scale, &D::new(3, p as i32 - 1));
            assert!(y.width_with(&mut cx)? <= tol);
            count += 1;
        }
    }
    assert_eq!((count, roots), (44, 2));
    Ok(())
}

#[test]
fn measured_ranges_match_arb_at_every_turn() -> Result {
    let mut count = 0;
    for line in include_str!("trig_integral_ranges.txt").lines() {
        let mut row = line.split_whitespace();
        let x = RealSet::from(Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?);
        let si = Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?;
        let lower = row.next().ok_or("Ci lower")?;
        let high = decimal(&mut row)?;
        assert_eq!(row.next(), None);
        for p in [1, 24] {
            let mut out = Context::new(p)?;
            assert_eq!(defined(x.si_at(p)?)?, si.round_with(&mut out)?, "{x:?}");
            let expected = if lower == "-inf" {
                let upper = out.with_rounding(Rounding::Ceiling).round(&high);
                SetImage::Partial(PartialRange::AtMost(upper))
            } else {
                let target = Bounds::new(lower.parse()?, high.clone())?;
                SetImage::Defined(target.round_with(&mut out)?)
            };
            assert_eq!(x.ci_at(p)?, expected, "{x:?}");
            count += 2;
        }
    }
    assert_eq!(count, 56);
    Ok(())
}

#[test]
fn exact_contacts_are_classified_before_rounding() -> Result {
    let one = D::ONE;
    let mut exact = Context::UNLIMITED;
    let small = D::new(1, 220);
    let under = exact.sub(&one, &small);
    let over = exact.add(&one, &small);
    let ball = |c, r| -> Result<RealSet> { Ok(Ball::new(c, r)?.into()) };
    let expected = RealSet::from(Bounds::new(D::ZERO, D::from(2))?).ci_at(7)?;
    assert!(matches!(
        expected,
        SetImage::Partial(PartialRange::AtMost(_))
    ));
    assert_eq!(ball(one.clone(), one.clone())?.ci_at(7)?, expected);
    assert_eq!(ball(one.clone(), over.clone())?.ci_at(7)?, expected);
    let positive = defined(ball(one.clone(), under.clone())?.ci_at(7)?)?;
    assert!(positive.as_bounds().0 < &D::from(-500));
    assert_eq!(ball(-&one, under)?.ci_at(7)?, SetImage::Undefined);
    assert_eq!(ball(-&one, one.clone())?.ci_at(7)?, SetImage::Undefined);
    let sliver = ball(-one, over)?.ci_at(7)?;
    assert!(matches!(sliver, SetImage::Partial(PartialRange::AtMost(y)) if y < D::from(-500)));
    let below = RealSet::from(Bounds::singleton("1e-1000000000000000200".parse()?)?);
    assert_eq!(below.ci_at(7), Err(RealError::Unresolved));
    Ok(())
}

#[test]
fn odd_sine_and_tiny_arguments() -> Result {
    let x = RealSet::from(Ball::new(D::from(-13), D::from(10))?);
    let y = RealSet::from(Bounds::new(D::from(3), D::from(23))?);
    assert_eq!(defined(x.si_at(20)?)?, defined(y.si_at(20)?)?.try_neg()?);
    let tiny: D = "1e-999999999999999999".parse()?;
    let z = RealSet::from(Bounds::singleton(tiny.clone())?);
    let mut out = Context::new(20)?;
    assert_eq!(
        defined(z.si_at(20)?)?,
        Bounds::new(out.next_minus(&tiny), tiny)?
    );
    assert!(defined(z.ci_at(20)?)?.contains("-2302585092994045681.13819069678878566".parse()?));
    let zero = RealSet::from(Bounds::singleton(D::ZERO)?);
    assert_eq!(defined(zero.si_at(12)?)?, Bounds::singleton(D::ZERO)?);
    assert_eq!(zero.ci_at(12)?, SetImage::Undefined);
    Ok(())
}

#[test]
fn out_of_domain_and_out_of_budget() -> Result {
    let huge: D = "1e1000000000000000001".parse()?;
    let nonpositive = RealSet::from(Bounds::new(-&huge, D::ZERO)?);
    assert_eq!(nonpositive.ci_at(12)?, SetImage::Undefined);
    let crossing = RealSet::from(Bounds::new(-&huge, D::ONE)?);
    let partial = RealSet::from(Bounds::new(D::ZERO, D::ONE)?);
    assert_eq!(crossing.ci_at(12)?, partial.ci_at(12)?);
    assert_eq!(crossing.si_at(12), Err(RealError::Limit));
    let big = RealSet::from(Bounds::singleton(huge)?);
    let edge = RealSet::from(Ball::new(D::from(128), D::new(1, 320))?);
    for evaluate in [RealSet::si_at, RealSet::ci_at] {
        assert_eq!(evaluate(&RealSet::Empty, 1)?, SetImage::Empty);
        for p in [0, 257, usize::MAX] {
            assert_eq!(evaluate(&partial, p), Err(RealError::Limit));
        }
        assert_eq!(evaluate(&big, 16), Err(RealError::Limit));
        assert_eq!(evaluate(&edge, 1), Err(RealError::Limit));
    }
    Ok(())
}
