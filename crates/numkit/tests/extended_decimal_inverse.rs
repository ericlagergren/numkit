//! Inverse hyperbolic images on decorated decimal intervals.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, MAX_EXPONENT, Rounding,
    Status,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

#[test]
fn mpfr_images_and_rays() -> Test {
    let mut count = 0;
    for line in include_str!("interval_inverse.txt").lines() {
        let mut fields = line.split_whitespace();
        let [op, a, b, _, _, lo, hi] = [(); 7].map(|_| fields.next().unwrap_or_default());
        let f = match op {
            "asinh" => E::asinh_with,
            "acosh" => E::acosh_with,
            "atanh" => E::atanh_with,
            _ => continue,
        };
        let finite = E::new(Some(a.parse()?), Some(b.parse()?));
        let left = E::new(None, Some(b.parse()?));
        let right = E::new(Some(a.parse()?), None).weaken(Decoration::Def);
        let (lo, hi) = (lo.parse()?, hi.parse()?);
        let left_dec = if op == "asinh" {
            Decoration::Dac
        } else {
            Decoration::Trv
        };
        let right_dec = if op == "atanh" {
            Decoration::Trv
        } else {
            Decoration::Def
        };
        for p in [7, 16, 34, 70] {
            let mut cx = Context::new(p)?.with_rounding(Rounding::Down);
            let lower = cx.with_rounding(Rounding::Floor).round(&lo);
            let upper = cx.with_rounding(Rounding::Ceiling).round(&hi);
            let y = E::new(Some(lower.clone()), Some(upper.clone()));
            assert_eq!(f(&finite, &mut cx)?, y, "{p} {line}");
            let limit = (op == "acosh").then_some(D::ZERO);
            let y = E::new(limit, Some(upper)).weaken(left_dec);
            assert_eq!(f(&left, &mut cx)?, y, "left {p} {line}");
            let y = E::new(Some(lower), None).weaken(right_dec);
            assert_eq!(f(&right, &mut cx)?, y, "right {p} {line}");
            assert_eq!(cx.rounding, Rounding::Down);
            count += 1;
        }
    }
    assert_eq!(count, 12);
    Ok(())
}

#[test]
fn clip_before_arithmetic() -> Test {
    let mut cx = Context::UNLIMITED;
    for x in [E::empty(), E::nai()] {
        assert_eq!(x.asinh_with(&mut cx)?, x);
        assert_eq!(x.acosh_with(&mut cx)?, x);
        assert_eq!(x.atanh_with(&mut cx)?, x);
    }
    let entire = E::entire();
    assert_eq!(entire.asinh_with(&mut cx)?, entire);
    let positive = E::new(Some(D::ZERO), None).weaken(Decoration::Trv);
    assert_eq!(entire.acosh_with(&mut cx)?, positive);
    let all = E::entire().weaken(Decoration::Trv);
    assert_eq!(entire.atanh_with(&mut cx)?, all);

    let outside = D::from_parts(false, 1u8.into(), MAX_EXPONENT + 1)?;
    let both = E::new(Some(-&outside), Some(outside.clone()));
    assert_eq!(both.atanh_with(&mut cx)?, all);
    let touch = E::new(Some(-outside), Some(D::ONE));
    let zero = E::new(Some(D::ZERO), Some(D::ZERO)).weaken(Decoration::Trv);
    assert_eq!(touch.acosh_with(&mut cx)?, zero);
    let below = E::new(None, Some(D::new(99999, 5)));
    assert_eq!(below.acosh_with(&mut cx)?, E::empty());
    for x in [
        E::new(None, Some(-D::ONE)),
        E::new(Some(D::ONE), None),
        E::new(Some(-D::ONE), Some(-D::ONE)),
        E::new(Some(D::ONE), Some(D::ONE)),
    ] {
        assert_eq!(x.atanh_with(&mut cx)?, E::empty());
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn signed_zeros_and_clamp() -> Test {
    let mut cx = Context::new(4)?.with_exponents(-1, 1)?.with_clamp(true);
    let left = E::new(None, Some(-D::ZERO));
    let right = E::new(Some(D::ZERO), None);
    for f in [E::asinh_with, E::atanh_with] {
        let a = f(&left, &mut cx)?;
        let b = f(&right, &mut cx)?;
        let (lo, hi) = a.as_bounds().ok_or("missing left image")?;
        assert!(lo.is_none());
        assert!(hi.is_some_and(|x| x.is_zero() && x.is_sign_negative()));
        let (lo, hi) = b.as_bounds().ok_or("missing right image")?;
        assert!(lo.is_some_and(|x| x.is_zero() && !x.is_sign_negative()));
        assert!(hi.is_none());
        assert_eq!(cx.clear_status(), Status::CLAMPED);
    }
    let y = E::entire().acosh_with(&mut cx)?;
    let (lo, hi) = y.into_bounds().ok_or("missing acosh image")?;
    let lower = lo.ok_or("missing lower bound")?;
    assert!(lower.is_zero() && !lower.is_sign_negative());
    assert_eq!(lower.exponent(), -2);
    assert!(hi.is_none());
    assert_eq!(cx.status(), Status::CLAMPED);
    Ok(())
}

#[test]
fn approach_both_poles_and_reject_saturation() -> Test {
    let mut cx = Context::new(8)?.with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let a: D = format!("0.{}", "9".repeat(500)).parse()?;
    let left = E::new(Some(-D::ONE), Some(a.clone()));
    let right = E::new(Some(-&a), Some(D::ONE));
    let y = D::new(57599285, 5);
    let lower = E::new(Some(-&y), None).weaken(Decoration::Trv);
    let upper = E::new(None, Some(y)).weaken(Decoration::Trv);
    assert_eq!(left.atanh_with(&mut cx)?, upper);
    assert_eq!(right.atanh_with(&mut cx)?, lower);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));

    // Rounding the positive lower bound down can saturate to a finite
    // number. It must still report the overflow.
    let mut narrow = Context::new(3)?.with_exponents(-1, 1)?;
    let positive = E::new(Some(a), Some(D::ONE));
    let result = positive.atanh_with(&mut narrow);
    assert_eq!(result, Err(ConversionError::Range));
    assert!(narrow.status().contains(Status::OVERFLOW));
    let mut exact = Context::UNLIMITED;
    assert_eq!(left.atanh_with(&mut exact), Err(ConversionError::Range));
    assert_eq!(exact.status(), Status::INSUFFICIENT_STORAGE);
    Ok(())
}
