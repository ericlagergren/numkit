//! Exact order decisions for reverse exponential and logarithm.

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
fn positivity_before_closure() -> Test {
    let mut cx = Context::UNLIMITED;
    let all = E::entire();
    let positive = E::new(Some(D::ZERO), None).weaken(Decoration::Trv);
    let negative = E::new(None, Some(D::ZERO)).weaken(Decoration::Trv);
    for x in [point(D::ZERO), point(-D::ZERO), negative.clone()] {
        assert!(x.exp_rev_with(&mut cx)?.is_empty());
        assert!(all.ln_rev_in_with(&x, &mut cx)?.is_empty());
    }
    assert_eq!(all.ln_rev_with(&mut cx)?, positive);
    let whole = E::entire().weaken(Decoration::Trv);
    assert_eq!(positive.exp_rev_with(&mut cx)?, whole);
    let c = E::new(None, Some(D::ONE));
    assert_eq!(c.exp_rev_with(&mut cx)?, negative);
    let x = closed(-D::ONE, D::from(2));
    let expected = closed(D::ZERO, D::ONE);
    assert_eq!(negative.ln_rev_in_with(&x, &mut cx)?, expected);
    let unit = point(D::ONE).weaken(Decoration::Trv);
    assert_eq!(point(D::ZERO).ln_rev_with(&mut cx)?, unit);
    for zero in [D::ZERO, -D::ZERO] {
        let x = point(zero.clone());
        let z = point(D::ONE).exp_rev_in_with(&x, &mut cx)?;
        let (lo, hi) = z.into_bounds().ok_or(ConversionError::Invalid)?;
        for side in [lo, hi] {
            let v = side.ok_or(ConversionError::Invalid)?;
            assert!(v.is_zero());
            assert_eq!(v.is_sign_negative(), zero.is_sign_negative());
        }
    }
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn reject_points_on_both_sides_of_the_exact_root() -> Test {
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    let two = point(D::from(2));
    let one = point(D::ONE);
    for n in [69, 70] {
        let x = point(D::new(n, 2));
        assert!(two.exp_rev_in_with(&x, &mut cx)?.is_empty());
    }
    for n in [27, 28] {
        let x = point(D::new(n, 1));
        assert!(one.ln_rev_in_with(&x, &mut cx)?.is_empty());
    }
    assert!(cx.status().is_empty());
    cx.raise(Status::OVERFLOW);
    let x = closed(D::new(6931, 4), D::new(6932, 4));
    let y = closed(D::new(69, 2), D::new(70, 2));
    assert_eq!(two.exp_rev_in_with(&x, &mut cx)?, y);
    let x = closed(D::new(2718, 3), D::new(2719, 3));
    let y = closed(D::new(27, 1), D::new(28, 1));
    assert_eq!(one.ln_rev_in_with(&x, &mut cx)?, y);
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
    Ok(())
}

#[test]
fn refine_order_with_private_flags() -> Test {
    let mut cx = Context::UNLIMITED;
    let two = point(D::from(2));
    let half = point(D::new(5, 1));
    // ln(2) is strictly inside each interval at both precisions.
    for (a, b) in [
        ("0.6931471805599453", "0.6931471805599454"),
        (
            "0.693147180559945309417232121458176568",
            "0.693147180559945309417232121458176569",
        ),
    ] {
        for x in [a.parse::<D>()?, b.parse::<D>()?] {
            let d = point(x.clone());
            assert!(two.exp_rev_in_with(&d, &mut cx)?.is_empty());
            assert!(d.ln_rev_in_with(&two, &mut cx)?.is_empty());
            let d = point(-x);
            assert!(half.exp_rev_in_with(&d, &mut cx)?.is_empty());
            assert!(d.ln_rev_in_with(&half, &mut cx)?.is_empty());
        }
    }
    let c = closed(D::ONE, D::from(4));
    let domain = closed(D::ZERO, D::ONE);
    assert_eq!(c.exp_rev_in_with(&domain, &mut cx)?, domain);
    let c = closed(-D::ONE, D::ONE);
    let domain = closed(D::ONE, D::from(2));
    assert_eq!(c.ln_rev_in_with(&domain, &mut cx)?, domain);
    assert!(cx.status().is_empty());
    let range = Err(ConversionError::Range);
    assert_eq!(two.exp_rev_with(&mut cx), range);
    assert_eq!(point(D::ONE).ln_rev_with(&mut cx), range);
    assert!(cx.status().contains(Status::INSUFFICIENT_STORAGE));
    Ok(())
}

#[test]
fn huge_targets_only_require_selected_edges() -> Test {
    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let huge = D::new(1, -100);
    let small = D::new(1, 10000);
    let large = D::new(1, -10000);
    let c = closed(small, large);
    let x = closed(-D::ONE, D::ONE);
    assert_eq!(c.exp_rev_in_with(&x, &mut cx)?, x);
    let c = closed(-&huge, huge.clone());
    let x = closed(D::ONE, D::from(2));
    assert_eq!(c.ln_rev_in_with(&x, &mut cx)?, x);
    assert!(cx.status().is_empty());

    let tiny = point(-&huge).ln_rev_with(&mut cx)?;
    assert_eq!(tiny, closed(D::ZERO, D::new(1, 4)));
    assert!(cx.status().contains(Status::UNDERFLOW));
    let range = Err(ConversionError::Range);
    assert_eq!(point(huge).ln_rev_with(&mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn resolves_beyond_old_scratch_limit_and_high_precision() -> Test {
    // Previously, 1 + 10⁻⁸¹⁹³ exceeded the 8,192-place scratch
    // logarithm budget. Now ln_certified resolves the strict order
    // x > ln(1 + x) cleanly as empty without touching caller flags.
    let t: D = format!("1.{}1", "0".repeat(8192)).parse()?;
    let x = point(D::new(1, 8193));
    let y = point(t);
    let mut cx = Context::new(2)?;
    assert!(y.exp_rev_in_with(&x, &mut cx)?.is_empty());
    assert!(x.ln_rev_in_with(&y, &mut cx)?.is_empty());
    assert!(cx.status().is_empty());

    let p = 4100;
    let mut cx = Context::new(p)?;
    let two = point(D::from(2));
    let exp_domain = closed(D::new(69, 2), D::ONE);
    let ln2_lo = Context::new(p)?
        .with_rounding(Rounding::Floor)
        .ln_certified(&D::from(2));
    let ln2_hi = Context::new(p)?
        .with_rounding(Rounding::Ceiling)
        .ln_certified(&D::from(2));
    assert_eq!(
        two.exp_rev_in_with(&exp_domain, &mut cx)?,
        closed(ln2_lo, ln2_hi)
    );

    let target = D::new(1, 2);
    let ln_domain = closed(D::ONE, D::from(2));
    let e_lo = Context::new(p)?
        .with_rounding(Rounding::Floor)
        .exp_certified(&target);
    let e_hi = Context::new(p)?
        .with_rounding(Rounding::Ceiling)
        .exp_certified(&target);
    assert_eq!(
        point(target).ln_rev_in_with(&ln_domain, &mut cx)?,
        closed(e_lo, e_hi)
    );
    Ok(())
}

#[test]
fn nai_precedes_empty() -> Test {
    let mut cx = Context::UNLIMITED;
    for (c, x) in [(E::nai(), E::empty()), (E::empty(), E::nai())] {
        assert!(c.exp_rev_in_with(&x, &mut cx)?.is_nai());
        assert!(c.ln_rev_in_with(&x, &mut cx)?.is_nai());
    }
    assert!(E::empty().exp_rev_with(&mut cx)?.is_empty());
    assert!(E::empty().ln_rev_with(&mut cx)?.is_empty());
    assert!(cx.status().is_empty());
    Ok(())
}
