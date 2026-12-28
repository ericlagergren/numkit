//! Input uncertainty, domain coverage and rounding near singularities.

use numkit::{Ball, ConversionError, Decimal, Fixed64, MAX_EXPONENT, Rounding};
use numkit_real::{
    Bounds, DecimalReal as Real, DecimalSet as RealSet, PartialRange, RealError, SetImage,
};

type Result = core::result::Result<(), Box<dyn std::error::Error>>;

fn interval(lo: i32, hi: i32) -> core::result::Result<Bounds, ConversionError> {
    Bounds::new(Decimal::from(lo), Decimal::from(hi))
}

#[test]
fn dependence_is_explicit() -> Result {
    let interval_input = RealSet::from(interval(-2, 3)?);
    let ball_input = RealSet::from(Ball::new(Decimal::new(5, 1), Decimal::new(25, 1))?);
    for x in [interval_input, ball_input] {
        assert_eq!(x.square_at(4)?, SetImage::Defined(interval(0, 9)?));
        assert_eq!(x.product_at(&x, 4)?, SetImage::Defined(interval(-6, 9)?));
    }
    Ok(())
}

#[test]
fn precision_cannot_resolve_a_measurement() -> Result {
    let measured = Bounds::new(Decimal::new(124, 2), Decimal::new(125, 2))?;
    let ball = Ball::new(Decimal::new(1245, 3), Decimal::new(5, 3))?;
    for x in [RealSet::from(measured.clone()), RealSet::from(ball)] {
        for p in [2, 3, 16, 100] {
            let SetImage::Defined(bounds) = x.bounds_at(p)? else {
                return Err("missing measurement".into());
            };
            assert!(bounds.encloses(measured.clone()));
            assert_eq!(bounds.try_round_to::<Fixed64<2>>(Rounding::HalfEven)?, None);
        }
        // Retry at low precision, then high. Neither pass changes the input.
        let _ = x.bounds_at(1)?;
        assert_eq!(x.bounds_at(20)?, SetImage::Defined(measured.clone()));
    }
    Ok(())
}

#[test]
fn roots_and_empty_inputs() -> Result {
    let x = RealSet::from(interval(-3, 4)?);
    assert_eq!(RealSet::Empty.sqrt_at(3)?, SetImage::Empty);
    assert_eq!(x.product_at(&RealSet::Empty, 3)?, SetImage::Empty);
    assert_eq!(RealSet::Empty.quotient_at(&x, 3)?, SetImage::Empty);
    assert_eq!(
        RealSet::from(interval(-9, -1)?).sqrt_at(3)?,
        SetImage::Undefined
    );
    assert_eq!(
        x.sqrt_at(3)?,
        SetImage::Partial(PartialRange::Bounded(interval(0, 2)?))
    );
    let tangent = Ball::new(Decimal::from(-3), Decimal::from(3))?;
    assert_eq!(
        RealSet::from(tangent).sqrt_at(3)?,
        SetImage::Partial(PartialRange::Bounded(interval(0, 0)?))
    );
    let positive = RealSet::from(interval(1, 2)?);
    assert_eq!(
        positive.sqrt_at(3)?,
        SetImage::Defined(Bounds::new(Decimal::ONE, Decimal::new(142, 2))?)
    );
    assert_eq!(positive.bounds_at(0), Err(RealError::Limit));
    assert_eq!(Real::from(-1).sqrt().enclose(2), Err(RealError::Domain));
    Ok(())
}

#[test]
fn a_pole_preserves_disjoint_rays() -> Result {
    let x = RealSet::from(interval(2, 4)?);
    let y = RealSet::from(interval(-3, 6)?);
    assert_eq!(
        x.quotient_at(&y, 2)?,
        SetImage::Partial(PartialRange::Split {
            left_upper: Decimal::new(-66, 2),
            right_lower: Decimal::new(33, 2),
        })
    );
    assert_eq!(
        RealSet::from(interval(-4, -2)?).quotient_at(&y, 2)?,
        SetImage::Partial(PartialRange::Split {
            left_upper: Decimal::new(-33, 2),
            right_lower: Decimal::new(66, 2),
        })
    );
    let zero = RealSet::from(Bounds::new(-Decimal::ZERO, Decimal::ZERO)?);
    assert_eq!(x.quotient_at(&zero, 2)?, SetImage::Undefined);
    assert_eq!(zero.quotient_at(&zero, 2)?, SetImage::Undefined);
    assert_eq!(
        zero.quotient_at(&y, 2)?,
        SetImage::Partial(PartialRange::Bounded(interval(0, 0)?))
    );
    assert_eq!(
        y.quotient_at(&y, 2)?,
        SetImage::Partial(PartialRange::Entire)
    );
    assert_eq!(
        x.quotient_at(&RealSet::from(interval(0, 2)?), 4)?,
        SetImage::Partial(PartialRange::AtLeast(Decimal::ONE))
    );
    assert_eq!(
        x.quotient_at(&RealSet::from(interval(-2, 0)?), 4)?,
        SetImage::Partial(PartialRange::AtMost(-Decimal::ONE))
    );
    Ok(())
}

#[test]
fn underflow_does_not_create_a_pole_or_valid_root() -> Result {
    let tiny = Decimal::from_parts(false, 1u8.into(), -MAX_EXPONENT - 2)?;
    let negative = RealSet::from(Bounds::singleton(-&tiny)?);
    assert_eq!(negative.sqrt_at(1)?, SetImage::Undefined);
    let a = RealSet::from(Bounds::singleton(tiny.clone())?);
    let b = RealSet::from(Ball::new(tiny, Decimal::ZERO)?);
    for divisor in [&a, &b] {
        assert_eq!(a.quotient_at(divisor, 1), Err(RealError::Unresolved));
        assert_eq!(
            a.quotient_at(divisor, 8)?,
            SetImage::Defined(interval(1, 1)?)
        );
    }
    Ok(())
}

#[test]
fn every_valid_sample_is_enclosed() -> Result {
    // Compare the exact quotient n/d by multiplying each claimed bound
    // by a small positive integer. No rounded oracle is involved.
    for (lo, hi) in [(-5, -2), (-2, 0), (-1, 2), (0, 0), (0, 2), (3, 5)] {
        for (a, b) in [(-7, -3), (-7, 0), (-7, 3), (0, 3), (3, 7)] {
            let x = RealSet::from(interval(lo, hi)?);
            let y = RealSet::from(interval(a, b)?);
            let image = x.quotient_at(&y, 2)?;
            assert_eq!(matches!(image, SetImage::Partial(_)), a <= 0 && b >= 0);
            for n in lo..=hi {
                for d in (a..=b).filter(|&d| d != 0) {
                    let numerator = Decimal::from(n * d.signum());
                    let denominator = Decimal::from(d.abs());
                    let above = |v: &Decimal| numerator >= v * &denominator;
                    let below = |v: &Decimal| numerator <= v * &denominator;
                    let contained = match &image {
                        SetImage::Defined(z) | SetImage::Partial(PartialRange::Bounded(z)) => {
                            let (l, u) = z.as_bounds();
                            above(l) && below(u)
                        }
                        SetImage::Partial(PartialRange::Split {
                            left_upper,
                            right_lower,
                        }) => below(left_upper) || above(right_lower),
                        SetImage::Partial(PartialRange::AtLeast(z)) => above(z),
                        SetImage::Partial(PartialRange::AtMost(z)) => below(z),
                        SetImage::Partial(PartialRange::Entire) => true,
                        _ => false,
                    };
                    assert!(contained, "{n}/{d} outside {image:?}");
                }
            }
        }
    }
    Ok(())
}
