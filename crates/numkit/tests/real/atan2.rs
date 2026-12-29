//! Polar angles, signed cuts, domain membership and metered evaluation.
use numkit::{
    Ball, Context, Decimal as D, MAX_EXPONENT,
    real::{
        Accuracy, Bounds, DecimalReal as Real, DecimalSet as RealSet, Limits, PartialRange,
        RealError, SetImage, Stop,
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn references() -> Test<Vec<(D, D, Bounds)>> {
    let mut values = Vec::new();
    for row in include_str!("atan2.txt")
        .lines()
        .filter(|s| !s.starts_with('#'))
    {
        let mut parts = row.split_whitespace();
        let mut number =
            || -> Test<D> { Ok(parts.next().ok_or("missing reference field")?.parse()?) };
        values.push((number()?, number()?, Bounds::new(number()?, number()?)?));
        assert!(parts.next().is_none());
    }
    assert_eq!(values.len(), 30);
    Ok(values)
}

fn defined(image: SetImage) -> Test<Bounds> {
    match image {
        SetImage::Defined(x) => Ok(x),
        _ => Err(format!("expected a defined image, got {image:?}").into()),
    }
}

fn span(a: i32, b: i32) -> Test<RealSet> {
    Ok(RealSet::from(Bounds::new(D::from(a), D::from(b))?))
}

#[test]
fn arb_points_on_axes_and_in_every_quadrant() -> Test {
    for (y, x, target) in references()? {
        let point = Real::try_from(y.clone())?.atan2(Real::try_from(x.clone())?);
        for digits in [6, 60] {
            let angle = point.enclose(digits)?;
            assert!(angle.encloses(target.clone()), "({x}, {y}) gave {angle}");
            assert!(angle.width_with(&mut Context::DEFAULT.clone())? <= D::new(1, digits as i32));
        }
        let a = RealSet::from(Bounds::singleton(y.clone())?);
        let b = RealSet::from(Bounds::singleton(x.clone())?);
        for p in [1, 16, 70] {
            let angle = defined(a.atan2_at(&b, p)?)?;
            assert!(
                angle.encloses(target.clone()),
                "({x}, {y}) at {p} digits gave {angle}"
            );
        }
    }
    Ok(())
}

#[test]
fn rectangular_images_cover_all_grid_points_and_the_cut() -> Test {
    let points = references()?;
    let mut sets = Vec::new();
    for lo in -2..=2 {
        for hi in lo..=2 {
            sets.push((lo, hi, span(lo, hi)?));
        }
    }
    for (yl, yh, y) in &sets {
        for (xl, xh, x) in &sets {
            let origin = *yl <= 0 && *yh >= 0 && *xl <= 0 && *xh >= 0;
            let image = y.atan2_at(x, 14)?;
            if (*xl, *xh, *yl, *yh) == (0, 0, 0, 0) {
                assert_eq!(image, SetImage::Undefined);
                continue;
            }
            let bounds = match image {
                SetImage::Partial(PartialRange::Bounded(v)) if origin => v,
                SetImage::Defined(v) if !origin => v,
                _ => return Err(format!("unexpected image {image:?} at {x:?}, {y:?}").into()),
            };
            for (v, u, angle) in points.iter().take(24) {
                if D::from(*xl) <= *u
                    && *u <= D::from(*xh)
                    && D::from(*yl) <= *v
                    && *v <= D::from(*yh)
                {
                    assert!(
                        bounds.encloses(angle.clone()),
                        "{bounds} at ({u}, {v}), inputs {x:?}, {y:?}"
                    );
                }
            }
        }
    }
    let cut = defined(span(-1, 1)?.atan2_at(&span(-3, -1)?, 20)?)?;
    let pi = Real::pi().enclose(40)?;
    assert!(cut.encloses(pi.clone()) && cut.encloses(pi.try_neg()?));
    let quarter = span(0, 1)?.atan2_at(&span(0, 1)?, 20)?;
    let SetImage::Partial(PartialRange::Bounded(q)) = quarter else {
        return Err("expected a partial first quadrant".into());
    };
    assert_eq!(*q.as_bounds().0, D::ZERO);
    assert!(*q.as_bounds().1 < D::from(2));
    Ok(())
}

#[test]
fn signed_zero_and_tangent_balls_choose_the_side_of_the_cut() -> Test {
    let positive = span(1, 2)?;
    let negative = span(-2, -1)?;
    for sign in [1, -1] {
        let zero = if sign < 0 { -D::ZERO } else { D::ZERO };
        let signed = Real::try_from(zero.clone())?;
        let angle = signed.clone().atan2(Real::from(-1)).enclose(10)?;
        let expected = (Real::from(sign) * Real::pi()).enclose(10)?;
        assert_eq!(angle, expected);
        let axis = signed.atan2(Real::from(1)).enclose(10)?;
        assert!(axis.is_singleton() && axis.contains_zero());
        for value in [axis.as_bounds().0, axis.as_bounds().1] {
            assert_eq!(value.is_sign_negative(), sign < 0);
        }
        let ball = RealSet::from(Ball::new(D::from(sign), D::ONE)?);
        let interval = if sign < 0 {
            Bounds::new(D::from(-2), zero.clone())?
        } else {
            Bounds::new(zero.clone(), D::from(2))?
        };
        let result = defined(ball.atan2_at(&negative, 16)?)?;
        assert_eq!(
            result,
            defined(RealSet::from(interval).atan2_at(&negative, 16)?)?
        );
        assert!(!result.contains_zero());
        let exact = RealSet::from(Ball::new(zero, D::ZERO)?);
        assert!(
            defined(exact.atan2_at(&negative, 16)?)?
                .as_bounds()
                .0
                .is_sign_negative()
                == (sign < 0)
        );
    }
    let both = RealSet::from(Bounds::new(-D::ZERO, D::ZERO)?);
    let hull = defined(both.atan2_at(&negative, 15)?)?;
    assert!(hull.contains_zero() && hull.width_with(&mut Context::DEFAULT.clone())? > D::from(6));
    let zeros = defined(both.atan2_at(&positive, 15)?)?;
    assert!(zeros.as_bounds().0.is_sign_negative() && !zeros.as_bounds().1.is_sign_negative());
    Ok(())
}

#[test]
fn underflow_does_not_create_a_partial_domain_or_overflow_a_tangent() -> Test {
    let tiny = D::from_parts(false, 1u8.into(), -MAX_EXPONENT - 2)?;
    let near = RealSet::from(Bounds::singleton(tiny.clone())?);
    assert_eq!(near.atan2_at(&near, 1), Err(RealError::Unresolved));
    assert!(defined(near.atan2_at(&near, 16)?)?.encloses(Real::from(1).atan().enclose(40)?));
    // The reciprocal of this x cannot fit. The angle stays near π/2.
    let vertical = Real::from(1).atan2(Real::try_from(tiny)?);
    assert_eq!(
        vertical.enclose(15)?,
        (Real::pi() / Real::from(2)).enclose(15)?
    );
    assert_eq!(RealSet::Empty.atan2_at(&near, 16)?, SetImage::Empty);
    assert_eq!(near.atan2_at(&RealSet::Empty, 16)?, SetImage::Empty);
    assert_eq!(near.atan2_at(&near, 0), Err(RealError::Limit));
    Ok(())
}

#[test]
fn lazy_origin_cut_refinement_and_budgets() -> Test {
    assert_eq!(
        Real::from(0).atan2(Real::from(0)).enclose(2),
        Err(RealError::Domain)
    );
    let one = Real::from(1);
    let ambiguous = &one - &one;
    assert_eq!(
        ambiguous.atan2(-&one).enclose_with_limit(3, 32),
        Err(RealError::Unresolved)
    );
    let close = Real::try_from("1.0000000000000000000000001".parse::<D>()?)? - &one;
    let near_cut = close.atan2(-&one);
    let evaluation = near_cut.evaluate(Accuracy::absolute(D::new(1, 10)), Limits::new(64));
    assert_eq!(evaluation.stop, Stop::Satisfied);
    assert!(evaluation.passes > 1 && *evaluation.result()?.as_bounds().0 > D::from(3));
    let angle = one.clone().atan2(one);
    let goal = Accuracy::absolute(D::new(1, 8));
    let mut limits = Limits::new(16);
    limits.max_nodes = 2;
    let complete = angle.evaluate(goal.clone(), limits);
    assert_eq!(complete.stop, Stop::Satisfied);
    assert_eq!(complete.work.nodes, 2);
    assert!(complete.work.terms > 0);
    limits.max_terms = complete.work.terms - 1;
    let stopped = angle.evaluate(goal, limits);
    assert_eq!(stopped.stop, Stop::Work);
    assert!(stopped.bounds.is_none());
    assert_eq!(stopped.work.terms, limits.max_terms);
    Ok(())
}
