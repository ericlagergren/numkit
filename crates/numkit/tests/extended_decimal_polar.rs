//! Unbounded polar limits and decorations at the cut and origin.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Rounding, Status,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: D) -> E {
    E::new(Some(x.clone()), Some(x))
}

// All nonzero bounds in these five-digit references have four decimal places.
fn angles(a: i128, b: i128, decoration: Decoration) -> E {
    E::new(Some(D::new(a, 4)), Some(D::new(b, 4))).weaken(decoration)
}

#[test]
fn no_finite_corner_except_the_origin() -> Test {
    let mut cx = Context::new(5)?;
    let up = E::new(Some(D::ZERO), None);
    let down = E::new(None, Some(-D::ZERO));
    let zero = point(D::ZERO);
    let entire = E::entire();
    for (y, x, lo, hi) in [
        (&up, &up, 0, 15708),
        (&up, &down, 15707, 31416),
        (&down, &down, -31416, -15707),
        (&down, &up, -15708, 0),
        (&up, &zero, 15707, 15708),
        (&down, &zero, -15708, -15707),
        (&zero, &down, 31415, 31416),
        (&zero, &up, 0, 0),
        (&entire, &zero, -15708, 15708),
        (&zero, &entire, 0, 31416),
        (&entire, &entire, -31416, 31416),
    ] {
        let expected = angles(lo, hi, Decoration::Trv);
        assert_eq!(y.atan2_with(x, &mut cx)?, expected, "{y:?} {x:?}");
    }
    Ok(())
}

#[test]
fn signed_zero_on_horizontal_rays() -> Test {
    let right = E::new(Some(D::ONE), None);
    let left = E::new(None, Some(-D::ONE));
    let mut cx = Context::new(5)?;
    for x in [D::ZERO, -D::ZERO] {
        let y = point(x.clone());
        let expected = if x.is_sign_negative() {
            angles(-31416, -31415, Decoration::Dac)
        } else {
            angles(31415, 31416, Decoration::Dac)
        };
        assert_eq!(y.atan2_with(&left, &mut cx)?, expected);
        let mut exact = Context::UNLIMITED;
        let image = y.atan2_with(&right, &mut exact)?;
        assert_eq!(image.decoration(), Decoration::Dac);
        let (lo, hi) = image.into_bounds().ok_or(ConversionError::Invalid)?;
        for bound in [lo, hi] {
            let v = bound.ok_or(ConversionError::Invalid)?;
            assert!(v.is_zero());
            assert_eq!(v.is_sign_negative(), x.is_sign_negative());
        }
        let partial = E::new(Some(D::ZERO), None);
        let result = y.atan2_with(&partial, &mut exact)?;
        assert_eq!(result, y.weaken(Decoration::Trv));
        assert!(exact.status().is_empty());
    }
    Ok(())
}

#[test]
fn one_sided_contact_and_branch_jumps() -> Test {
    let mut cx = Context::new(5)?;
    let left = point(-D::ONE);
    let above = E::new(Some(D::ZERO), Some(D::ONE));
    let below = E::new(Some(-D::ONE), Some(-D::ZERO));
    let upper = angles(23561, 31416, Decoration::Dac);
    let lower = angles(-31416, -23561, Decoration::Dac);
    assert_eq!(above.atan2_with(&left, &mut cx)?, upper);
    assert_eq!(below.atan2_with(&left, &mut cx)?, lower);
    let regular = angles(23561, 23562, Decoration::Com);
    assert_eq!(point(D::ONE).atan2_with(&left, &mut cx)?, regular);
    let weak = above.weaken(Decoration::Def);
    let expected = upper.weaken(Decoration::Def);
    assert_eq!(weak.atan2_with(&left, &mut cx)?, expected);

    let across = E::new(Some(-D::ONE), Some(D::ONE));
    let cut = angles(-31416, 31416, Decoration::Def);
    let partial = angles(-31416, 31416, Decoration::Trv);
    let weak = left.clone().weaken(Decoration::Trv);
    for y in [
        E::new(Some(-D::ONE), Some(D::ZERO)),
        E::new(Some(-D::ZERO), Some(D::ONE)),
        E::new(Some(-D::ZERO), Some(D::ZERO)),
        E::entire(),
    ] {
        assert_eq!(y.atan2_with(&left, &mut cx)?, cut);
        assert_eq!(y.atan2_with(&across, &mut cx)?, partial);
        assert_eq!(y.atan2_with(&weak, &mut cx)?, partial);
    }
    Ok(())
}

#[test]
fn finite_corners_and_unbounded_edges() -> Test {
    let mut cx = Context::new(5)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let entire = E::entire();
    let one = point(D::ONE);
    let right = E::new(Some(D::ONE), None);
    let left = E::new(None, Some(-D::ONE));
    let up = E::new(Some(D::ONE), None);
    let vertical = angles(-15708, 15708, Decoration::Dac);
    let upper = angles(0, 31416, Decoration::Dac);
    let quadrant = angles(0, 15708, Decoration::Dac);
    let sector = angles(23561, 31416, Decoration::Dac);
    assert_eq!(entire.atan2_with(&one, &mut cx)?, vertical);
    assert_eq!(one.atan2_with(&entire, &mut cx)?, upper);
    assert_eq!(up.atan2_with(&right, &mut cx)?, quadrant);
    assert_eq!(one.atan2_with(&left, &mut cx)?, sector);

    let result = point(-D::ONE).atan2_with(&right, &mut cx)?;
    let angle = angles(-7854, 0, Decoration::Dac);
    assert_eq!(result, angle);
    let (_, hi) = result.into_bounds().ok_or(ConversionError::Invalid)?;
    assert!(hi.is_some_and(|v| v.is_zero() && v.is_sign_negative()));
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    let flags = cx.status();
    assert!(flags.contains(Status::OVERFLOW | Status::ROUNDED));
    Ok(())
}

#[test]
fn empty_nai_and_work_limits() -> Test {
    let zero = E::new(Some(-D::ZERO), Some(D::ZERO));
    let ray = E::new(None, Some(-D::ONE));
    let empty = E::empty();
    let nai = E::nai();
    for mut cx in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        assert_eq!(empty.atan2_with(&nai, &mut cx)?, nai);
        assert_eq!(nai.atan2_with(&empty, &mut cx)?, nai);
        assert_eq!(empty.atan2_with(&ray, &mut cx)?, empty);
        assert_eq!(ray.atan2_with(&empty, &mut cx)?, empty);
        assert_eq!(zero.atan2_with(&zero, &mut cx)?, empty);
        assert!(cx.status().is_empty());
        let range = Err(ConversionError::Range);
        assert_eq!(zero.atan2_with(&ray, &mut cx), range);
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(ray.atan2_with(&zero, &mut cx), range);
        assert_eq!(cx.status(), Status::INSUFFICIENT_STORAGE);
    }

    let p = 4100;
    let mut cx = Context::new(p)?;
    let cut = zero.atan2_with(&ray, &mut cx)?;
    let (Some(lo), Some(hi)) = cut.into_bounds().ok_or("missing bounds")? else {
        return Err("expected bounded cut".into());
    };
    assert_eq!(lo, -&hi);
    let pi_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .atan2_certified(&D::ZERO, &-D::ONE);
    let pi_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .atan2_certified(&D::ZERO, &-D::ONE);
    assert!(hi >= pi_lo_200 && hi <= pi_hi_200);

    let vertical = ray.atan2_with(&zero, &mut cx)?;
    let (Some(v_lo), Some(v_hi)) = vertical.into_bounds().ok_or("missing bounds")? else {
        return Err("expected bounded vertical ray".into());
    };
    assert!(v_lo < v_hi);
    let neg_half_pi_lo_200 = Context::new(200)?
        .with_rounding(Rounding::Floor)
        .atan2_certified(&-D::ONE, &D::ZERO);
    let neg_half_pi_hi_200 = Context::new(200)?
        .with_rounding(Rounding::Ceiling)
        .atan2_certified(&-D::ONE, &D::ZERO);
    assert!(v_lo >= neg_half_pi_lo_200 && v_hi <= neg_half_pi_hi_200);
    assert!(&v_hi - &v_lo <= D::new(1, p as i32 - 2));
    Ok(())
}
