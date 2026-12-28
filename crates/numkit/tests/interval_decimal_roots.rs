//! Directed scalar root vectors, domain clipping and reciprocal rays.
#![cfg(feature = "alloc")]

use numkit::{
    Ball, Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Interval,
    MAX_EXPONENT, Rounding, Status,
};

type I = Interval<D>;
type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn closed(a: D, b: D) -> E {
    E::new(Some(a), Some(b))
}

#[test]
fn directed_mpfr_endpoints() -> Test {
    let mut checked = 0;
    for row in include_str!("decimal_roots.txt").lines() {
        let parts: Vec<_> = row.split_whitespace().collect();
        let mut cx = Context::new(parts[0].parse()?)?
            .with_exponents(parts[1].parse()?, parts[2].parse()?)?
            .with_clamp(true);
        let n: i32 = parts[3].parse()?;
        let x = I::singleton(parts[4].parse()?)?;
        let extended = E::from(x.clone());
        let (a, b) = if n < 0 {
            (
                x.recip_nth_root_with(n.unsigned_abs(), &mut cx),
                extended.recip_nth_root_with(n.unsigned_abs(), &mut cx),
            )
        } else {
            (
                x.nth_root_with(n.unsigned_abs(), &mut cx),
                extended.nth_root_with(n.unsigned_abs(), &mut cx),
            )
        };
        // The floor and ceiling columns include status masks after ':'.
        let [lo, hi] = [parts[12], parts[13]].map(|s| s.split(':').next().unwrap_or_default());
        if [lo, hi].iter().any(|s| s.ends_with("Infinity")) {
            assert_eq!(a, Err(ConversionError::Range));
            assert_eq!(b, Err(ConversionError::Range));
            assert!(cx.status().contains(Status::OVERFLOW));
        } else {
            let (lower, upper) = a?.into_bounds();
            assert_eq!(lower.to_string(), lo, "{row}");
            assert_eq!(upper.to_string(), hi, "{row}");
            assert_eq!(b?, closed(lower, upper));
        }
        checked += 1;
    }
    assert_eq!(checked, 52);
    Ok(())
}

#[test]
fn signed_domains_and_zero() -> Test {
    let mut cx = Context::UNLIMITED;
    let x = I::new(D::from(-32), D::from(243))?;
    assert_eq!(
        x.nth_root_with(5, &mut cx)?,
        I::new(D::from(-2), D::from(3))?
    );
    assert_eq!(x.nth_root_with(0, &mut cx), Err(ConversionError::Invalid));
    assert_eq!(x.nth_root_with(4, &mut cx), Err(ConversionError::Invalid));
    assert_eq!(
        x.recip_nth_root_with(4, &mut cx),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        x.recip_nth_root_with(3, &mut cx),
        Err(ConversionError::DivisionByZero)
    );
    let left = I::new(D::from(-8), -D::ONE)?;
    assert_eq!(left.cbrt_with(&mut cx)?, I::new(D::from(-2), -D::ONE)?);
    assert_eq!(
        left.recip_nth_root_with(3, &mut cx)?,
        I::new(-D::ONE, D::new(-5, 1))?
    );
    let zeros = I::new(-D::ZERO, D::ZERO)?;
    for n in [2, 3] {
        let (a, b) = zeros.nth_root_with(n, &mut cx)?.into_bounds();
        assert!(a.is_zero() && a.is_sign_negative());
        assert!(b.is_zero() && !b.is_sign_negative());
        assert_eq!(
            zeros.recip_nth_root_with(n, &mut cx),
            Err(ConversionError::DivisionByZero)
        );
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn avoid_intermediate_rounding_and_overflow() -> Test {
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    let x = I::singleton(D::from(7))?;
    let result = x.recip_nth_root_with(3, &mut cx)?;
    assert_eq!(result, I::new(D::new(52, 2), D::new(53, 2))?);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    let staged = I::singleton(D::ONE)?.div_with(&x.cbrt_with(&mut cx)?, &mut cx)?;
    assert_eq!(staged.as_bounds().0, &D::new(5, 1));

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let huge = I::singleton(D::new(1, -12))?;
    assert_eq!(huge.cbrt_with(&mut cx), Err(ConversionError::Range));
    assert!(cx.status().contains(Status::OVERFLOW));
    let tiny = I::singleton(D::new(1, 4))?;
    assert_eq!(huge.recip_nth_root_with(3, &mut cx)?, tiny);
    assert!(cx.clear_status().contains(Status::SUBNORMAL));
    let x = I::singleton(D::new(-1, -15))?;
    let (lo, hi) = x.recip_nth_root_with(3, &mut cx)?.into_bounds();
    assert_eq!(lo, D::new(-1, 4));
    assert!(hi.is_zero() && hi.is_sign_negative());
    assert!(cx.status().contains(Status::UNDERFLOW | Status::INEXACT));
    Ok(())
}

#[test]
fn decorations_and_clipping() -> Test {
    let mut cx = Context::UNLIMITED;
    let full = E::entire();
    assert_eq!(full.cbrt_with(&mut cx)?, full);
    let half = E::new(Some(D::ZERO), None).weaken(Decoration::Trv);
    assert_eq!(full.nth_root_with(4, &mut cx)?, half);
    assert_eq!(full.recip_nth_root_with(4, &mut cx)?, half);
    let clipped = D::from_parts(true, 1u8.into(), MAX_EXPONENT + 1)?;
    let x = closed(clipped, D::from(16));
    assert_eq!(
        x.nth_root_with(4, &mut cx)?,
        closed(D::ZERO, D::from(2)).weaken(Decoration::Trv)
    );
    let right = E::new(Some(D::new(5, 1)), None).weaken(Decoration::Trv);
    assert_eq!(x.recip_nth_root_with(4, &mut cx)?, right);
    let invalid = E::new(None, Some(-D::ONE));
    assert!(invalid.nth_root_with(2, &mut cx)?.is_empty());
    assert!(invalid.recip_nth_root_with(2, &mut cx)?.is_empty());
    let z = E::new(None, Some(-D::ZERO)).nth_root_with(2, &mut cx)?;
    let Some((Some(a), Some(b))) = z.into_bounds() else {
        return Err(ConversionError::Invalid.into());
    };
    assert!(a.is_zero() && a.is_sign_negative());
    assert!(b.is_zero() && b.is_sign_negative());
    let x = closed(D::ONE, D::from(8)).weaken(Decoration::Def);
    assert_eq!(x.cbrt_with(&mut cx)?.decoration(), Decoration::Def);
    assert_eq!(
        x.recip_nth_root_with(3, &mut cx)?.decoration(),
        Decoration::Def
    );
    for special in [E::nai(), E::empty()] {
        assert_eq!(special.nth_root_with(0, &mut cx)?, special);
        let pair = special.recip_nth_root_split_with(0, &mut cx)?;
        assert_eq!(pair, (special, None));
    }
    assert_eq!(
        full.nth_root_with(0, &mut cx),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        full.recip_nth_root_with(0, &mut cx),
        Err(ConversionError::Invalid)
    );
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn reciprocal_rays_and_unbounded_limits() -> Test {
    let mut cx = Context::UNLIMITED;
    let left = E::new(None, Some(D::new(-5, 1))).weaken(Decoration::Trv);
    let right = E::new(Some(D::new(25, 2)), None).weaken(Decoration::Trv);
    let x = closed(D::from(-8), D::from(64));
    let pair = x.recip_nth_root_split_with(3, &mut cx)?;
    assert_eq!(pair, (left.clone(), Some(right.clone())));
    assert_eq!(
        x.recip_nth_root_with(3, &mut cx)?,
        E::entire().weaken(Decoration::Trv)
    );
    for (x, expected) in [
        (closed(D::from(-8), D::ZERO), left),
        (closed(-D::ZERO, D::from(64)), right),
        (closed(D::ZERO, D::ZERO), E::empty()),
        (E::entire(), E::entire().weaken(Decoration::Trv)),
    ] {
        assert_eq!(x.recip_nth_root_split_with(3, &mut cx)?, (expected, None));
    }
    let away = E::new(None, Some(-D::ONE));
    let y = away.recip_nth_root_with(3, &mut cx)?;
    assert_eq!(y.decoration(), Decoration::Dac);
    let Some((Some(a), Some(b))) = y.into_bounds() else {
        return Err(ConversionError::Invalid.into());
    };
    assert_eq!(a, -D::ONE);
    assert!(b.is_zero() && b.is_sign_negative());
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn retain_only_required_finite_edges() -> Test {
    let mut exact = Context::UNLIMITED;
    let all = E::entire().weaken(Decoration::Trv);
    let x = closed(D::from(-2), D::from(2));
    assert_eq!(x.recip_nth_root_with(3, &mut exact)?, all);
    assert!(exact.status().is_empty());
    assert_eq!(
        x.recip_nth_root_split_with(3, &mut exact),
        Err(ConversionError::Invalid)
    );
    assert!(exact.status().contains(Status::INVALID_OPERATION));

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let small = D::new(1, 12);
    let x = closed(-&small, small);
    assert_eq!(x.recip_nth_root_with(3, &mut cx)?, all);
    assert!(cx.status().is_empty());
    assert_eq!(
        x.recip_nth_root_split_with(3, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.clear_status().contains(Status::OVERFLOW));
    let big = D::new(1, -15);
    let span = closed(-&big, big.clone());
    assert_eq!(span.recip_nth_root_split_with(3, &mut cx)?, (all, None));
    assert!(cx.clear_status().contains(Status::UNDERFLOW));
    let one_sided = closed(-big, D::ONE);
    assert!(one_sided.recip_nth_root_split_with(3, &mut cx)?.1.is_some());
    Ok(())
}

#[test]
fn ball_domains_and_recentring() -> Test {
    let mut cx = Context::UNLIMITED;
    let x = Ball::new(D::new(45, 1), D::new(35, 1))?;
    assert_eq!(
        x.cbrt_with(&mut cx)?.into_parts(),
        (D::new(15, 1), D::new(5, 1))
    );
    let left = Ball::new(D::new(-45, 1), D::new(35, 1))?;
    let y = left.recip_nth_root_with(3, &mut cx)?;
    assert_eq!(y.into_parts(), (D::new(-75, 2), D::new(25, 2)));
    let tangent = Ball::new(D::from(8), D::from(8))?;
    assert_eq!(
        tangent.nth_root_with(2, &mut cx)?.into_parts(),
        (D::from(2), D::from(2))
    );
    assert_eq!(
        tangent.recip_nth_root_with(2, &mut cx),
        Err(ConversionError::DivisionByZero)
    );
    assert_eq!(
        left.nth_root_with(2, &mut cx),
        Err(ConversionError::Invalid)
    );
    assert_eq!(
        x.recip_nth_root_with(0, &mut cx),
        Err(ConversionError::Invalid)
    );
    assert!(cx.status().is_empty());

    let mut cx = Context::new(2)?.with_rounding(Rounding::Floor);
    let x = Ball::new(D::from(7), D::ZERO)?;
    let y = x.recip_nth_root_with(3, &mut cx)?;
    assert!(y.contains(&D::new(52, 2)) && y.contains(&D::new(53, 2)));
    assert_eq!(cx.rounding, Rounding::Floor);
    Ok(())
}

#[test]
fn ball_input_range_and_clamped_signed_zero() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let tiny = Ball::new(D::new(45, 7), D::new(35, 7))?;
    let y = tiny.recip_nth_root_with(3, &mut cx)?;
    assert_eq!(y.into_parts(), (D::from(75), D::from(25)));
    let huge = Ball::new(D::new(1, -12), D::ZERO)?;
    let y = huge.recip_nth_root_with(3, &mut cx)?;
    assert_eq!(y.into_parts(), (D::new(1, 4), D::ZERO));
    assert!(!cx.status().intersects(Status::OVERFLOW | Status::UNDERFLOW));

    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let all = E::entire().weaken(Decoration::Trv);
    assert_eq!(
        E::entire().recip_nth_root_split_with(3, &mut cx)?,
        (all, None)
    );
    assert!(cx.status().is_empty());
    for sign in [false, true] {
        let zero = Ball::new(D::ZERO.with_sign(sign), D::ZERO)?;
        let y = zero.cbrt_with(&mut cx)?;
        assert!(y.is_singleton() && y.center().is_zero());
        assert_eq!(y.center().is_sign_negative(), sign);
        assert_eq!(y.center().exponent(), -2);
        assert_eq!(y.radius().exponent(), -2);
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    Ok(())
}

#[test]
fn guarded_underflow_is_not_a_pole() -> Test {
    let mut cx = Context::new(3)?;
    let tiny = |k: u8| D::from_parts(false, k.into(), -MAX_EXPONENT - 10);
    let x = Ball::new(tiny(2)?, tiny(1)?)?;
    assert_eq!(
        x.recip_nth_root_with(3, &mut cx),
        Err(ConversionError::Range)
    );
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(!cx.status().contains(Status::DIVISION_BY_ZERO));
    Ok(())
}

#[test]
fn root_work_and_exactness_limits() -> Test {
    let mut cx = Context::new(10)?;
    let x = I::singleton(D::ONE)?;
    for n in [1025, u32::MAX] {
        assert_eq!(x.nth_root_with(n, &mut cx), Err(ConversionError::Range));
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
        assert_eq!(
            x.recip_nth_root_with(n, &mut cx),
            Err(ConversionError::Range)
        );
        assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    let mut cx = Context::new(100)?;
    let x = I::singleton(D::from(2))?;
    assert_eq!(x.nth_root_with(1024, &mut cx), Err(ConversionError::Range));
    assert_eq!(cx.clear_status(), Status::INSUFFICIENT_STORAGE);
    let mut exact = Context::UNLIMITED;
    let x = I::singleton(D::from(27))?;
    assert_eq!(
        x.recip_nth_root_with(3, &mut exact),
        Err(ConversionError::Invalid)
    );
    assert!(exact.status().contains(Status::INVALID_OPERATION));
    Ok(())
}
