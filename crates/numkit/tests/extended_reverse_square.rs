//! Exact domain clipping before rounding reverse square boundaries.
#![cfg(feature = "alloc")]

use numkit::{
    Context, ConversionError, Decimal as D, Decoration, ExtendedInterval, MAX_EXPONENT, Rounding,
    Status,
};

type E = ExtendedInterval<D>;
type Domain = (Option<i128>, Option<i128>);
type Test = Result<(), Box<dyn std::error::Error>>;

fn set((lo, hi): Domain) -> E {
    E::new(lo.map(D::from), hi.map(D::from))
}

fn interval(a: i128, b: i128) -> E {
    set((Some(a), Some(b)))
}

fn trivial(a: i128, b: i128) -> E {
    interval(a, b).weaken(Decoration::Trv)
}

fn sets(values: &[i128]) -> Vec<Domain> {
    let mut result = Vec::new();
    let ends = values.iter().copied().map(Some).chain([None]);
    for a in ends.clone() {
        for b in ends.clone() {
            if !matches!((a, b), (Some(x), Some(y)) if x > y) {
                result.push((a, b));
            }
        }
    }
    result
}

fn contains((lo, hi): Domain, numerator: i128, denominator: i128) -> bool {
    lo.is_none_or(|v| v * denominator <= numerator)
        && hi.is_none_or(|v| numerator <= v * denominator)
}

// For these targets all roots are integers. Sampling every half unit
// separates adjacent components. Only rays reach either sentinel at ±7.
fn witnesses(target: Domain, domain: Domain) -> (E, E) {
    let mut start = None;
    let mut runs = Vec::new();
    for n in -14..=15 {
        if n < 15 && contains(domain, n, 2) && contains(target, n * n, 4) {
            let _ = start.get_or_insert(n);
        } else if let Some(a) = start.take() {
            let b = n - 1;
            let lo = (a > -14).then_some(a / 2);
            let hi = (b < 14).then_some(b / 2);
            runs.push(set((lo, hi)).weaken(Decoration::Trv));
        }
    }
    assert!(runs.len() <= 2);
    let mut runs = runs.into_iter();
    let left = runs.next().unwrap_or_else(E::empty);
    let right = runs.next().unwrap_or_else(E::empty);
    (left, right)
}

#[test]
fn exact_forward_grid() -> Test {
    let mut cx = Context::UNLIMITED;
    let domains = sets(&[-5, -4, -3, -2, -1, 0, 1, 2, 3, 4, 5]);
    let mut count = 0;
    for target in sets(&[-9, -4, -1, 0, 1, 4, 9]) {
        let y = set(target);
        for &domain in &domains {
            let x = set(domain);
            let expected = witnesses(target, domain);
            let pair = y.square_rev_to_pair_in_with(&x, &mut cx)?;
            assert_eq!(pair, expected, "{target:?} {domain:?}");
            let hull = y.square_rev_in_with(&x, &mut cx)?;
            assert_eq!(hull, expected.0.hull(expected.1));
            count += 1;
        }
    }
    assert_eq!(count, 3827);
    assert!(cx.status().is_empty());
    Ok(())
}

#[test]
fn irrational_boundary_and_false_grid_points() -> Test {
    let target = interval(2, 2);
    let mut cx = Context::new(2)?
        .with_rounding(Rounding::Down)
        .with_traps(Status::INEXACT);
    for n in [-15, -14, 14, 15] {
        let d = E::new(Some(D::new(n, 1)), Some(D::new(n, 1)));
        let hull = target.square_rev_in_with(&d, &mut cx)?;
        assert!(hull.is_empty());
    }
    assert!(cx.status().is_empty());
    cx.raise(Status::OVERFLOW);
    let d = E::new(Some(D::new(141, 2)), Some(D::new(142, 2)));
    let positive = E::new(Some(D::new(14, 1)), Some(D::new(15, 1)));
    let negative = E::new(Some(D::new(-15, 1)), Some(D::new(-14, 1)));
    let right = positive.weaken(Decoration::Trv);
    let left = negative.weaken(Decoration::Trv);
    let pair = target.square_rev_to_pair_in_with(&d, &mut cx)?;
    assert_eq!(pair, (right.clone(), E::empty()));
    assert_eq!(target.square_rev_to_pair_with(&mut cx)?, (left, right));
    assert_eq!(cx.rounding, Rounding::Down);
    assert_eq!(cx.check(), Err(Status::INEXACT));
    assert!(cx.status().contains(Status::OVERFLOW | Status::ROUNDED));
    Ok(())
}

#[test]
fn only_surviving_edges_require_roots() -> Test {
    let mut cx = Context::UNLIMITED;
    let target = interval(2, 4);
    assert_eq!(target.square_rev_with(&mut cx)?, trivial(-2, 2));
    let d = E::new(Some(D::new(15, 1)), Some(D::from(2)));
    let pair = target.square_rev_to_pair_in_with(&d, &mut cx)?;
    assert_eq!(pair, (d.weaken(Decoration::Trv), E::empty()));
    assert!(cx.status().is_empty());
    let invalid = Err(ConversionError::Invalid);
    assert_eq!(target.square_rev_to_pair_with(&mut cx), invalid);
    assert!(cx.status().contains(Status::INVALID_OPERATION));

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let huge = D::from_parts(false, 1u8.into(), MAX_EXPONENT)?;
    let target = E::new(Some(D::from(2)), Some(huge.clone()));
    let d = interval(2, 3);
    let hull = target.square_rev_in_with(&d, &mut cx)?;
    assert_eq!(hull, trivial(2, 3));
    let rays = E::new(Some(huge), None);
    let entire = E::entire().weaken(Decoration::Trv);
    assert_eq!(rays.square_rev_with(&mut cx)?, entire);
    assert!(rays.square_rev_in_with(&d, &mut cx)?.is_empty());
    assert!(cx.status().is_empty());
    let range = Err(ConversionError::Range);
    assert_eq!(rays.square_rev_to_pair_with(&mut cx), range);
    assert!(cx.status().contains(Status::OVERFLOW));
    Ok(())
}

#[test]
fn signed_zeros_and_touching_rounded_rays() -> Test {
    let mut cx = Context::UNLIMITED;
    for t in [D::ZERO, -D::ZERO] {
        let point = E::new(Some(t.clone()), Some(t));
        let (only, empty) = point.square_rev_to_pair_with(&mut cx)?;
        assert!(empty.is_empty());
        let (lo, hi) = only.into_bounds().ok_or(ConversionError::Invalid)?;
        assert!(lo.is_some_and(|v| v.is_zero() && v.is_sign_negative()));
        assert!(hi.is_some_and(|v| v.is_zero() && !v.is_sign_negative()));
    }
    let negative = E::new(Some(-D::ZERO), Some(-D::ZERO));
    let keep = negative.square_rev_in_with(&negative, &mut cx)?;
    let (lo, hi) = keep.into_bounds().ok_or(ConversionError::Invalid)?;
    for v in [lo, hi] {
        assert!(v.is_some_and(|z| z.is_zero() && z.is_sign_negative()));
    }

    let mut cx = Context::new(3)?.with_exponents(-2, 2)?;
    let target = E::new(Some(D::new(1, 500)), None);
    let (left, right) = target.square_rev_to_pair_with(&mut cx)?;
    let a = E::new(None, Some(-D::ZERO)).weaken(Decoration::Trv);
    let b = E::new(Some(D::ZERO), None).weaken(Decoration::Trv);
    assert_eq!((left, right), (a, b));
    assert!(cx.status().contains(Status::UNDERFLOW));
    Ok(())
}

#[test]
fn nai_precedes_empty() -> Test {
    let mut cx = Context::UNLIMITED;
    let (empty, nai) = (E::empty(), E::nai());
    for (y, x) in [(&empty, &nai), (&nai, &empty)] {
        let (a, b) = y.square_rev_to_pair_in_with(x, &mut cx)?;
        assert!(a.is_nai() && b.is_nai());
        assert!(y.square_rev_in_with(x, &mut cx)?.is_nai());
    }
    for y in [empty, interval(-9, -1)] {
        let (a, b) = y.square_rev_to_pair_with(&mut cx)?;
        assert!(a.is_empty() && b.is_empty());
    }
    assert!(cx.status().is_empty());
    Ok(())
}
