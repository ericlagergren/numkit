//! Reverse hyperbolic cosine over exact domains and outward Decimal grids.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, Rounding, Status,
};

type E = ExtendedInterval<D>;
type Test = Result<(), Box<dyn std::error::Error>>;

fn point(x: D) -> E {
    E::new(Some(x.clone()), Some(x))
}

fn closed(a: D, b: D) -> E {
    E::new(Some(a), Some(b)).weaken(Decoration::Trv)
}

#[test]
fn one_joins_the_two_sides_at_zero() -> Test {
    let one = point(D::ONE);
    let mut cx = Context::UNLIMITED;
    let (only, empty) = one.cosh_rev_to_pair_with(&mut cx)?;
    assert_eq!(only.decoration(), Decoration::Trv);
    assert!(empty.is_empty());
    let (lo, hi) = only.into_bounds().ok_or(ConversionError::Invalid)?;
    assert!(lo.is_some_and(|x| x.is_zero() && x.is_sign_negative()));
    assert!(hi.is_some_and(|x| x.is_zero() && !x.is_sign_negative()));
    for zero in [D::ZERO, -D::ZERO] {
        let d = point(zero.clone());
        let result = one.cosh_rev_in_with(&d, &mut cx)?;
        let (lo, hi) = result.into_bounds().ok_or(ConversionError::Invalid)?;
        for v in [lo, hi] {
            let x = v.ok_or(ConversionError::Invalid)?;
            assert_eq!(x.is_sign_negative(), zero.is_sign_negative());
            assert!(x.is_zero());
        }
    }
    let domain = E::new(Some(D::ONE), None);
    assert!(one.cosh_rev_in_with(&domain, &mut cx)?.is_empty());
    assert!(point(D::ZERO).cosh_rev_with(&mut cx)?.is_empty());
    let all = E::entire().weaken(Decoration::Trv);
    assert_eq!(domain.cosh_rev_to_pair_with(&mut cx)?, (all, E::empty()));
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn two_reflected_components_and_one_sided_survivors() -> Test {
    // acosh(1.25) = ln(2), acosh(2.125) = ln(4).
    let target = closed(D::new(125, 2), D::new(2125, 3));
    let mut cx = Context::new(4)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    cx.raise(Status::OVERFLOW);
    let inner = D::new(6931, 4);
    let outer = D::new(1387, 3);
    let left = closed(-&outer, -&inner);
    let right = closed(inner, outer);
    let pair = target.cosh_rev_to_pair_with(&mut cx)?;
    assert_eq!(pair, (left.clone(), right.clone()));
    let hull = left.hull(right);
    assert_eq!(target.cosh_rev_with(&mut cx)?, hull);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));

    let d = closed(-D::ONE, D::ONE);
    for mut exact in [Context::UNLIMITED, Context::new(Context::MAX_PRECISION)?] {
        for x in [D::ONE, -D::ONE] {
            let pt = point(x);
            let result = target.cosh_rev_to_pair_in_with(&pt, &mut exact)?;
            assert_eq!(result, (pt.weaken(Decoration::Trv), E::empty()));
        }
        assert_eq!(target.cosh_rev_in_with(&d, &mut exact)?, d);
        assert!(exact.status().is_empty());
        let range = Err(ConversionError::Range);
        assert_eq!(target.cosh_rev_to_pair_in_with(&d, &mut exact), range);
        assert_eq!(exact.clear_status(), Status::INSUFFICIENT_STORAGE);
    }
    Ok(())
}

#[test]
fn clip_irrational_boundaries_before_rounding() -> Test {
    let c = point(D::new(125, 2));
    let mut cx = Context::new(2)?;
    for text in [
        "0.69",
        "0.70",
        "0.6931471805599453",
        "0.6931471805599454",
        "0.693147180559945309417232121458176568",
        "0.693147180559945309417232121458176569",
    ] {
        let x: D = text.parse()?;
        for d in [point(-&x), point(x)] {
            assert!(c.cosh_rev_in_with(&d, &mut cx)?.is_empty());
        }
    }
    assert!(cx.status().is_empty());
    let d = closed(D::new(-6932, 4), D::new(-6931, 4));
    let pair = c.cosh_rev_to_pair_in_with(&d, &mut cx)?;
    let expected = closed(D::new(-70, 2), D::new(-69, 2));
    assert_eq!(pair, (expected, E::empty()));
    Ok(())
}

#[test]
fn unbounded_targets_skip_unselected_roots() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let huge = D::new(1, -10000);
    let ray = E::new(Some(huge.clone()), None);
    let all = E::entire().weaken(Decoration::Trv);
    assert_eq!(ray.cosh_rev_with(&mut cx)?, all);
    let d = closed(-D::ONE, D::ONE);
    assert!(ray.cosh_rev_in_with(&d, &mut cx)?.is_empty());
    let c = closed(D::ZERO, huge);
    assert_eq!(c.cosh_rev_in_with(&d, &mut cx)?, d);
    assert!(cx.status().is_empty());
    let range = Err(ConversionError::Range);
    assert_eq!(ray.cosh_rev_to_pair_with(&mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn underflow_does_not_join_the_rays() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let x: D = "1.00000000000000000001".parse()?;
    let c = E::new(Some(x), None);
    let (left, right) = c.cosh_rev_to_pair_with(&mut cx)?;
    let expected = E::new(None, Some(-D::ZERO)).weaken(Decoration::Trv);
    assert_eq!(left, expected);
    let expected = E::new(Some(D::ZERO), None).weaken(Decoration::Trv);
    assert_eq!(right, expected);
    assert!(cx.status().contains(Status::UNDERFLOW));
    assert!(c.cosh_rev_in_with(&point(D::ZERO), &mut cx)?.is_empty());
    Ok(())
}

#[test]
fn resolves_beyond_old_4096_limit_and_high_precision() -> Test {
    let mut cx = Context::new(3)?;
    for (c, d) in [(E::nai(), E::empty()), (E::empty(), E::nai())] {
        let (a, b) = c.cosh_rev_to_pair_in_with(&d, &mut cx)?;
        assert!(a.is_nai() && b.is_nai());
        assert!(c.cosh_rev_in_with(&d, &mut cx)?.is_nai());
    }
    assert!(E::empty().cosh_rev_with(&mut cx)?.is_empty());
    assert!(cx.status().is_empty());
    // For x = 10⁻⁵⁰⁰⁰ the upper bound for acosh(1 + x²/2) requires >10,000
    // comparison digits to separate from x. Doubling past 4,096 resolves it.
    let c = point(format!("1.{}5", "0".repeat(10000)).parse()?);
    let x = point(D::new(1, 5000));
    assert!(c.cosh_rev_in_with(&x, &mut cx)?.is_empty());
    assert!(cx.status().is_empty());

    let p = 5000;
    let mut cx = Context::new(p)?;
    let target = closed(D::new(125, 2), D::new(2125, 3));
    let domain = closed(D::from(-2), D::from(2));
    let ln2_lo = Context::new(p)?
        .with_rounding(Rounding::Floor)
        .ln_certified(&D::from(2));
    let ln4_hi = Context::new(p)?
        .with_rounding(Rounding::Ceiling)
        .ln_certified(&D::from(4));
    let (left, right) = target.cosh_rev_to_pair_in_with(&domain, &mut cx)?;
    let Some((Some(l_lo), Some(l_hi))) = left.into_bounds() else {
        return Err("expected bounded left component".into());
    };
    let Some((Some(r_lo), Some(r_hi))) = right.into_bounds() else {
        return Err("expected bounded right component".into());
    };
    let eps = D::new(1, p as i32 - 2);
    assert!(r_lo <= ln2_lo && r_hi >= ln4_hi);
    assert!(l_lo <= -&ln4_hi && l_hi >= -&ln2_lo);
    assert!(r_lo >= &ln2_lo - &eps && r_hi <= &ln4_hi + &eps);
    assert!(l_lo >= -&ln4_hi - &eps && l_hi <= -&ln2_lo + eps);
    assert_eq!(
        target.cosh_rev_in_with(&domain, &mut cx)?,
        closed(l_lo, r_hi)
    );
    Ok(())
}
