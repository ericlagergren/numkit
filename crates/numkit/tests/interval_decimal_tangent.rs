//! Tangent branches and periodic images of decorated decimal intervals.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval,
    MAX_EXPONENT, Rounding, Status,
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
    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert_eq!(one.tan_with(&mut cx), Err(ConversionError::Range));
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }

    let p = 4500;
    let mut cx = Context::new(p)?;
    let tan_one = one.tan_with(&mut cx)?;
    let tan1_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .tan_certified(&D::ONE);
    let tan1_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .tan_certified(&D::ONE);
    assert!(I::new(tan1_lo_200, tan1_hi_200)?.encloses(tan_one.clone()));
    let (s1, c1) = one.sin_cos_with(&mut cx)?;
    let q1 = s1.div_with(&c1, &mut cx)?;
    assert!(tan_one.clone().intersection(q1).is_some());
    assert!(tan_one.width_with(&mut Context::new(16)?)? <= D::new(1, p as i32 - 3));

    let split_arc = E::new(Some(D::ONE), Some(D::from(2)));
    let (left, right) = split_arc.tan_split_with(&mut cx)?;
    let right = right.ok_or("expected split right ray")?;
    let (s2, c2) = I::singleton(D::from(2))?.sin_cos_with(&mut cx)?;
    let q2 = s2.div_with(&c2, &mut cx)?;
    let (q2_lo, q2_hi) = q2.into_bounds();
    let left_hi = left
        .as_bounds()
        .and_then(|(_, hi)| hi)
        .ok_or("missing left upper bound")?;
    let right_lo = right
        .as_bounds()
        .and_then(|(lo, _)| lo)
        .ok_or("missing right lower bound")?;
    assert!(left_hi >= &q2_lo && left_hi <= &(q2_hi + D::new(1, p as i32 - 3)));
    assert!(
        right_lo <= tan_one.as_bounds().1
            && right_lo >= &(tan_one.as_bounds().0.clone() - D::new(1, p as i32 - 3))
    );

    // Magnitudes beyond 2^64 also work for tan_with and tan_split_with.
    let mut cx16 = Context::new(16)?;
    let ten30 = D::new(1, -30);
    let narrow_hi = ten30.clone() + D::new(1, 3);
    let narrow = I::new(ten30.clone(), narrow_hi.clone())?;
    let narrow_tan = narrow.tan_with(&mut cx16)?;
    let t_lo = Context::new(16)?
        .with_rounding(Rounding::Floor)
        .tan_certified(&ten30);
    let t_hi = Context::new(16)?
        .with_rounding(Rounding::Ceiling)
        .tan_certified(&narrow_hi);
    assert!(narrow_tan.encloses(I::new(t_lo.clone(), t_hi)?));
    let wide_hi = ten30.clone() + D::from(2);
    let wide_large = E::new(Some(ten30), Some(wide_hi.clone()));
    let wide_hi_tan = Context::new(16)?
        .with_rounding(Rounding::Ceiling)
        .tan_certified(&wide_hi);
    match wide_large.tan_split_with(&mut cx16)? {
        (l, Some(r)) => {
            assert!(l.as_bounds().and_then(|(_, hi)| hi) >= Some(&wide_hi_tan));
            assert!(r.as_bounds().and_then(|(lo, _)| lo) <= Some(&t_lo));
        }
        (only, None) => {
            assert!(only.contains(t_lo) && only.contains(wide_hi_tan));
        }
    }

    let ten100 = D::new(1, -100);
    let mut cx10 = Context::new(10)?;
    for delta in [D::from(5), D::new(35, 1), D::new(3141, 3)] {
        let hi = ten100.clone() + delta;
        let arc = I::new(ten100.clone(), hi.clone())?;
        assert_eq!(arc.tan_with(&mut cx10), Err(ConversionError::Invalid));
        let ext = E::from(arc);
        assert_eq!(ext.tan_with(&mut cx10)?, entire());
        let (left, right) = ext.tan_split_with(&mut cx10)?;
        if let Some(r) = right {
            let t_lo = Context::new(10)?
                .with_rounding(Rounding::Floor)
                .tan_certified(&ten100);
            let t_hi = Context::new(10)?
                .with_rounding(Rounding::Ceiling)
                .tan_certified(&hi);
            assert!(left.as_bounds().and_then(|(_, u)| u) >= Some(&t_hi));
            assert!(r.as_bounds().and_then(|(l, _)| l) <= Some(&t_lo));
        } else {
            assert_eq!(left, entire());
        }
    }

    // Equal negative endpoint cosine signs with width 3.5 ∈ (π, 4): two poles.
    let two_poles = I::new(ten100.clone() + D::ONE, ten100.clone() + D::new(45, 1))?;
    assert_eq!(two_poles.tan_with(&mut cx10), Err(ConversionError::Invalid));
    assert_eq!(
        E::from(two_poles).tan_split_with(&mut cx10)?,
        (entire(), None)
    );

    // Equal positive endpoint cosine signs with width 3.141 ∈ (STEP, π): zero poles,
    // exercising the widened split_point path in tangent::analyze.
    let lo_zero_pole = ten100.clone() + D::new(11893, 4);
    let hi_zero_pole = ten100 + D::new(43303, 4);
    let zero_pole = I::new(lo_zero_pole.clone(), hi_zero_pole.clone())?;
    let bounded = zero_pole.tan_with(&mut cx10)?;
    let t_lo = Context::new(10)?
        .with_rounding(Rounding::Floor)
        .tan_certified(&lo_zero_pole);
    let t_hi = Context::new(10)?
        .with_rounding(Rounding::Ceiling)
        .tan_certified(&hi_zero_pole);
    assert!(bounded.contains(t_lo) && bounded.contains(t_hi));
    assert_eq!(
        E::from(zero_pole).tan_split_with(&mut cx10)?,
        (E::from(bounded), None)
    );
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
