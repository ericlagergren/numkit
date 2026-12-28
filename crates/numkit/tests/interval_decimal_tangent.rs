//! Tangent branches and periodic images of decorated decimal intervals.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval,
    MAX_EXPONENT, Status,
};

type E = ExtendedInterval<D>;
type I = Interval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn entire() -> E {
    E::entire().weaken(Decoration::Trv)
}

fn rays(upper: D, lower: D) -> (E, Option<E>) {
    let left = E::new(None, Some(upper)).weaken(Decoration::Trv);
    let right = E::new(Some(lower), None).weaken(Decoration::Trv);
    (left, Some(right))
}

#[test]
fn unbounded_and_absent_inputs() -> Test {
    let mut cx = Context::UNLIMITED;
    for x in [E::empty(), E::nai()] {
        let expected = (x.clone(), x.clone());
        assert_eq!(x.sin_cos_with(&mut cx)?, expected);
        assert_eq!(x.tan_with(&mut cx)?, x);
        assert_eq!(x.tan_split_with(&mut cx)?, (x, None));
    }
    let right = E::new(Some(D::ONE), None);
    let left = E::new(None, Some(-D::ONE)).weaken(Decoration::Def);
    for x in [right, left, E::entire()] {
        let unit = E::new(Some(-D::ONE), Some(D::ONE)).weaken(x.decoration());
        let (s, c) = x.sin_cos_with(&mut cx)?;
        assert_eq!(s, unit);
        assert_eq!(c, unit);
        assert_eq!(x.tan_with(&mut cx)?, entire());
        assert_eq!(x.tan_split_with(&mut cx)?, (entire(), None));
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn decorations_and_signed_zero() -> Test {
    let mut cx = Context::new(5)?;
    let x = E::new(Some(D::ZERO), Some(D::ONE)).weaken(Decoration::Def);
    let sine = E::new(Some(D::ZERO), Some(D::new(84148, 5)));
    let cosine = E::new(Some(D::new(54030, 5)), Some(D::ONE));
    let tangent = E::new(Some(D::ZERO), Some(D::new(15575, 4)));
    let expected = tangent.weaken(Decoration::Def);
    assert_eq!(x.sin_with(&mut cx)?, sine.weaken(Decoration::Def));
    assert_eq!(x.cos_with(&mut cx)?, cosine.weaken(Decoration::Def));
    assert_eq!(x.tan_with(&mut cx)?, expected);
    assert_eq!(x.tan_split_with(&mut cx)?, (expected, None));

    let mut cx = Context::UNLIMITED;
    let zero = I::new(-D::ZERO, D::ZERO)?;
    let (lo, hi) = zero.tan_with(&mut cx)?.into_bounds();
    assert!(lo.is_zero() && lo.is_sign_negative());
    assert!(hi.is_zero() && !hi.is_sign_negative());
    let point = E::from(I::singleton(-D::ZERO)?);
    let image = point.tan_with(&mut cx)?;
    let (lo, hi) = image.into_bounds().ok_or(ConversionError::Invalid)?;
    for z in [lo, hi] {
        assert!(z.is_some_and(|v| v.is_zero() && v.is_sign_negative()));
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn one_pole_and_rounding_the_gap_closed() -> Test {
    let mut cx = Context::new(5)?;
    let x = I::new(D::ONE, D::from(2))?;
    assert_eq!(x.tan_with(&mut cx), Err(ConversionError::Invalid));
    let x = E::from(x);
    let expected = rays(D::new(-21850, 4), D::new(15574, 4));
    assert_eq!(x.tan_split_with(&mut cx)?, expected);
    assert_eq!(x.tan_with(&mut cx)?, entire());

    let a = E::new(Some(D::new(5, 1)), Some(D::new(36, 1)));
    let expected = rays(D::new(50, 2), D::new(54, 2));
    let mut two = Context::new(2)?;
    assert_eq!(a.tan_split_with(&mut two)?, expected);
    let mut one = Context::new(1)?;
    assert_eq!(a.tan_split_with(&mut one)?, (entire(), None));
    Ok(())
}

#[test]
fn equal_endpoint_signs_can_hide_two_poles() -> Test {
    let mut cx = Context::new(5)?;
    let a = I::new(D::new(-15705, 4), D::new(15705, 4))?;
    let b = I::new(D::new(-1571, 3), D::new(1571, 3))?;
    let expected = I::new(D::new(-33747, 1), D::new(33747, 1))?;
    assert_eq!(a.tan_with(&mut cx)?, expected);
    assert_eq!(b.tan_with(&mut cx), Err(ConversionError::Invalid));
    let two = E::from(b);
    assert_eq!(two.tan_split_with(&mut cx)?, (entire(), None));

    let huge = D::from_parts(false, 9u8.into(), MAX_EXPONENT)?;
    let wide = I::new(-&huge, huge)?;
    let mut exact = Context::UNLIMITED;
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(wide.tan_with(&mut exact), invalid);
    assert_eq!(E::from(wide).tan_with(&mut exact)?, entire());
    assert!(exact.status().is_empty());
    Ok(())
}

#[test]
fn narrow_crossing_and_undecided_sign() -> Test {
    let mut cx = Context::new(5)?;
    let a = "1.57079632679489661".parse()?;
    let b = "1.57079632679489663".parse()?;
    let x = E::new(Some(a), Some(b));
    let expected = rays(D::new(-92861, -12), D::new(10832, -13));
    assert_eq!(x.tan_split_with(&mut cx)?, expected);

    // Just below π/2, the five-digit request cannot decide the sign
    // even with guard digits. A singleton does not contain a pole.
    let near = "1.5707963267948966192313216916397514420985846996875529104874722961539082";
    let y = I::singleton(near.parse()?)?;
    assert_eq!(y.tan_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.clear_status().contains(Status::INSUFFICIENT_STORAGE));
    let z = E::from(y.clone());
    let range = Err(ConversionError::Range);
    assert_eq!(z.tan_split_with(&mut cx), range);
    let result = y.tan_with(&mut Context::new(16)?)?;
    assert!(result.as_bounds().0 > &D::ZERO);
    Ok(())
}

#[test]
fn selected_finite_boundary_must_fit() -> Test {
    let x = E::new(Some(D::new(157079, 5)), Some(D::new(15708, 4)));
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    assert_eq!(x.tan_with(&mut cx)?, entire());
    assert!(!cx.status().contains(Status::OVERFLOW));
    let range = Err(ConversionError::Range);
    assert_eq!(x.tan_split_with(&mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn tiny_arguments_and_budget() -> Test {
    let mut cx = Context::new(5)?;
    let tiny = I::singleton(D::new(1, 500))?;
    let expected = I::new(D::new(1, 500), D::new(10001, 504))?;
    assert_eq!(tiny.tan_with(&mut cx)?, expected);
    let negative = tiny.try_neg()?;
    assert_eq!(negative.tan_with(&mut cx)?, expected.try_neg()?);
    let one = I::singleton(D::ONE)?;
    for mut cx in [Context::UNLIMITED, Context::new(4097)?] {
        assert_eq!(one.tan_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn a_rounded_ball_can_admit_a_spurious_pole() -> Test {
    let mut cx = Context::new(5)?;
    let near = Ball::new(D::new(1570795, 6), D::new(1, 6))?;
    let outward = near.interval_with(&mut cx)?;
    assert_eq!(outward.tan_with(&mut cx), Err(ConversionError::Invalid));
    let y = near.tan_with(&mut cx)?;
    assert!(y.contains(&D::new(42977, -1)));
    assert!(y.contains(&D::new(30601, -2)));
    let crossing = Ball::new(D::new(1570796, 6), D::new(1, 6))?;
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(crossing.tan_with(&mut cx), invalid);
    let wide = Ball::new(D::ZERO, D::from(2))?;
    assert_eq!(wide.tan_with(&mut cx), invalid);

    let zero = Ball::new(-D::ZERO, D::ZERO)?;
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let (c, r) = zero.tan_with(&mut cx)?.into_parts();
    assert!(c.is_sign_negative() && c.is_zero() && r.is_zero());
    assert_eq!((c.exponent(), r.exponent()), (-2, -2));
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}
