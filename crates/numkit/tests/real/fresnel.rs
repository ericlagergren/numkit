//! Independent normalized Fresnel point and range references.

use numkit::{
    Ball, Context, Decimal as D, Rounding,
    real::{Bounds, DecimalSet as RealSet, RealError, SetImage},
};

type Result<T = ()> = core::result::Result<T, Box<dyn std::error::Error>>;
type Evaluate = fn(&RealSet, usize) -> core::result::Result<SetImage, RealError>;
const BOTH: [Evaluate; 2] = [RealSet::fresnel_c_at, RealSet::fresnel_s_at];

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
fn arb_points_and_maximum_precision() -> Result {
    let mut count = 0;
    for line in include_str!("../fresnel.txt").lines() {
        let mut row = line.split_whitespace();
        let x = decimal(&mut row)?;
        let p = if x == D::from(16) { 256 } else { 34 };
        let outside = x.abs() > D::from(16);
        let input = RealSet::from(Bounds::singleton(x)?);
        for evaluate in BOTH {
            let target = Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?;
            count += 1;
            // The scalar references extend past the measured domain.
            if outside {
                assert_eq!(evaluate(&input, p), Err(RealError::Limit));
                continue;
            }
            let got = defined(evaluate(&input, p)?)?;
            assert_eq!(got, target.round_with(&mut Context::new(p)?)?);
        }
        assert_eq!(row.next(), None);
    }
    assert_eq!(count, 54);
    Ok(())
}

#[test]
fn ranges_against_all_turns() -> Result {
    let mut count = 0;
    for line in include_str!("fresnel_ranges.txt").lines() {
        let mut row = line.split_whitespace();
        let input = RealSet::from(Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?);
        for evaluate in BOTH {
            // Oracle evaluates every applicable turn at ±√m, even for
            // the full interval from −16 to 16 with 256 such points.
            let target = Bounds::new(decimal(&mut row)?, decimal(&mut row)?)?;
            for p in [1, 16] {
                let got = defined(evaluate(&input, p)?)?;
                assert_eq!(got, target.round_with(&mut Context::new(p)?)?, "{input:?}");
                count += 1;
            }
        }
        assert_eq!(row.next(), None);
    }
    assert_eq!(count, 52);
    Ok(())
}

#[test]
fn squared_ties_on_both_sides_of_turns() -> Result {
    // At one output digit the outward squares at these endpoints
    // coincide with a stationary square just outside the measurement.
    for (text, k, mode) in [
        ("1.7320508075688773", 3, Rounding::Floor),
        ("2.4494897427831781", 6, Rounding::Floor),
        ("3.3166247903553998", 11, Rounding::Ceiling),
        ("3.4641016151377545", 12, Rounding::Ceiling),
    ] {
        let x: D = text.parse()?;
        let mut exact = Context::UNLIMITED;
        let m = D::from(k);
        assert_ne!(exact.mul(&x, &x), m);
        assert_eq!(Context::new(17)?.with_rounding(mode).mul(&x, &x), m);
        assert!(include_str!("fresnel_ranges.txt").contains(text));
    }
    Ok(())
}

#[test]
fn odd_reflection_ball_and_interval() -> Result {
    let ball = RealSet::from(Ball::new(D::new(-375, 2), D::new(125, 2))?);
    let opposite = RealSet::from(Bounds::new(D::new(25, 1), D::from(5))?);
    let mixed = RealSet::from(Ball::new(D::ZERO, D::from(3))?);
    for evaluate in BOTH {
        let y = defined(evaluate(&opposite, 24)?)?;
        assert_eq!(defined(evaluate(&ball, 24)?)?, y.try_neg()?);
        let z = defined(evaluate(&mixed, 24)?)?;
        assert_eq!(z, z.clone().try_neg()?);
        assert!(z.contains(D::ZERO));
    }
    Ok(())
}

#[test]
fn tiny_signed_images_and_limits() -> Result {
    let x: D = "1e-999999999999999999".parse()?;
    let input = RealSet::from(Bounds::singleton(x.clone())?);
    let mut cx = Context::new(22)?;
    let c = defined(input.fresnel_c_at(22)?)?;
    assert_eq!(c, Bounds::new(cx.next_minus(&x), x.clone())?);
    let s = defined(input.fresnel_s_at(22)?)?;
    assert_eq!(s, Bounds::new(D::ZERO, cx.next_plus(&D::ZERO))?);
    let negative = RealSet::from(Bounds::singleton(-x)?);
    assert_eq!(defined(negative.fresnel_s_at(22)?)?, s.try_neg()?);
    for evaluate in BOTH {
        assert_eq!(evaluate(&RealSet::Empty, 1)?, SetImage::Empty);
        for p in [0, 257, usize::MAX] {
            assert_eq!(evaluate(&input, p), Err(RealError::Limit));
        }
        for sign in [-1, 1] {
            let edge = RealSet::from(Ball::new(D::from(sign * 16), D::new(1, 200))?);
            assert_eq!(evaluate(&edge, 1), Err(RealError::Limit));
        }
        let huge = RealSet::from(Bounds::singleton("1e1000000000000000001".parse()?)?);
        assert_eq!(evaluate(&huge, 10), Err(RealError::Limit));
        let zero = Bounds::singleton(D::ZERO)?;
        assert_eq!(defined(evaluate(&zero.clone().into(), 1)?)?, zero);
    }
    Ok(())
}
