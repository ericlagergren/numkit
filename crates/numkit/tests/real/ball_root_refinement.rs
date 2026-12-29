//! Uniform simple-root enclosures and bounds on the variation of the root.
use numkit::{
    Ball, Context, ConversionError, Decimal as D, MAX_EXPONENT, Rational,
    real::{
        BallPolynomial as P, BallRefinementStop as Stop, BallRootRefinement, Bounds, RealError,
    },
};

type Test<T = ()> = Result<T, Box<dyn std::error::Error>>;

fn family(coefficients: &[(i32, i32)]) -> Test<P> {
    let a = coefficients
        .iter()
        .map(|&(c, r)| Ball::new(D::from(c), D::from(r)))
        .collect::<Result<Vec<_>, _>>()?;
    Ok(P::new(&a)?)
}

fn geometry(r: &BallRootRefinement, domain: &Bounds, target: &D, budget: u32) -> Test {
    let (l, h) = r.bounds.as_bounds();
    let actual = h.to_rational()? - l.to_rational()?;
    assert!(domain.encloses(r.bounds.clone()));
    assert!(r.steps <= budget);
    assert!(r.minimum_width >= D::ZERO);
    assert!(r.minimum_width.to_rational()? <= actual && actual <= r.width.to_rational()?);
    assert_eq!(r.stop == Stop::Tolerance, r.width <= *target);
    assert_eq!(r.stop == Stop::Uncertainty, r.minimum_width > *target);
    if r.stop == Stop::Limit {
        assert_eq!(r.steps, budget);
    }
    Ok(())
}

#[test]
fn independent_linear_extrema_at_low_precision() -> Test {
    let domain = Bounds::new(D::from(-3), D::from(3))?;
    let mut count = 0;
    for (a, radius) in [(-7, 1), (-4, 2), (4, 2), (7, 1), (3, 0)] {
        for c in -2..=2 {
            for spread in [0, 1] {
                let p = family(&[(a, radius), (c, spread)])?;
                // The exact extrema of −C/A occur at corners since A
                // has fixed sign and each parameter varies independently.
                let mut roots = Vec::new();
                for slope in [a - radius, a + radius] {
                    for intercept in [c - spread, c + spread] {
                        let n = Rational::from_integer(i128::from(-intercept));
                        let d = Rational::from_integer(i128::from(slope));
                        roots.push(n.checked_div(&d)?);
                    }
                }
                roots.sort();
                let variation = &roots[3] - &roots[0];
                for (digits, budget) in [(2, 0), (2, 1), (9, 9), (34, 12)] {
                    let target = D::new(1, 7);
                    let r = p.refine_simple_root_at(&domain, digits, &target, budget)?;
                    geometry(&r, &domain, &target, budget)?;
                    let (lo, hi) = r.bounds.as_bounds();
                    assert!(lo.to_rational()? <= roots[0] && roots[3] <= hi.to_rational()?);
                    assert!(r.minimum_width.to_rational()? <= variation);
                    if spread > 0 || (radius > 0 && c != 0 && digits >= 9) {
                        assert_eq!(r.stop, Stop::Uncertainty);
                    }
                    count += 1;
                }
            }
        }
    }
    assert_eq!(count, 200);
    Ok(())
}

#[test]
fn exact_and_inexact_uncertainty_floors() -> Test {
    let domain = Bounds::new(-D::ONE, D::ONE)?;
    for slope in [2, -2] {
        let p = family(&[(slope, 0), (0, 1)])?;
        for (t, stop) in [
            (D::new(99, 2), Stop::Uncertainty),
            (D::ONE, Stop::Tolerance),
        ] {
            let r = p.refine_simple_root_at(&domain, 4, &t, 1)?;
            geometry(&r, &domain, &t, 1)?;
            assert_eq!(r.width, D::ONE);
            assert_eq!(r.minimum_width, r.width);
            assert_eq!(r.stop, stop);
        }
    }
    // 2/7 lies strictly between the two outward bounds at low precision.
    // The floor alone cannot refute a request for exactly that lower bound.
    let p = family(&[(7, 0), (0, 1)])?;
    let t = D::new(28, 2);
    let r = p.refine_simple_root_at(&domain, 2, &t, 12)?;
    geometry(&r, &domain, &t, 12)?;
    assert_eq!(r.minimum_width, t);
    assert_eq!(r.width, D::new(3, 1));
    assert_eq!(r.stop, Stop::Stalled);
    let high = p.refine_simple_root_at(&domain, 16, &t, 12)?;
    assert_eq!(high.stop, Stop::Uncertainty);
    Ok(())
}

#[test]
fn fresh_proofs_and_newton_budget() -> Test {
    let domain = Bounds::new(D::ONE, D::from(2))?;
    let p = family(&[(1, 0), (0, 0), (-2, 0)])?;
    let target = D::new(1, 24);
    for budget in [0, 1, 2, 8] {
        let r = p.refine_simple_root_at(&domain, 32, &target, budget)?;
        geometry(&r, &domain, &target, budget)?;
        let (l, h) = r.bounds.as_bounds();
        let (a, b) = (l.to_rational()?, h.to_rational()?);
        let two = Rational::from_integer(2);
        assert!(&a * &a < two && two < &b * &b);
        assert!(r.minimum_width.is_zero());
        assert_eq!(
            r.stop,
            if budget == 8 {
                Stop::Tolerance
            } else {
                Stop::Limit
            }
        );
    }
    let stuck = p.refine_simple_root_at(&domain, 2, &D::ZERO, 8)?;
    assert_eq!(stuck.stop, Stop::Stalled);
    assert_eq!(stuck.minimum_width, D::ZERO);

    // Rounding the endpoints outward at two digits hides the sign
    // change of (x−1)(x−3). Exactly one Newton step proves the root.
    let x = Bounds::new(D::new(999, 3), D::new(1001, 3))?;
    let shifted = family(&[(1, 0), (-4, 0), (3, 0)])?;
    assert_eq!(
        shifted.refine_simple_root_at(&x, 2, &D::ONE, 0),
        Err(RealError::Unresolved)
    );
    let exact = shifted.refine_simple_root_at(&x, 2, &D::ZERO, 1)?;
    assert_eq!(exact.steps, 1);
    assert_eq!(exact.bounds, Bounds::singleton(D::ONE)?);
    assert_eq!(exact.stop, Stop::Tolerance);
    for box_ in [&exact.bounds, &domain] {
        let r = shifted.refine_simple_root_at(box_, 16, &D::ZERO, 0);
        if box_.is_singleton() {
            assert_eq!(r?.bounds, exact.bounds);
        } else {
            // The derivative vanishes at 2 even though 1 is a root.
            assert_eq!(r, Err(RealError::Unresolved));
        }
    }
    Ok(())
}

#[test]
fn recheck_isolated_boxes_and_signed_coefficient_extremes() -> Test {
    // x² + bx + c, |b| ≤ 1, c in [−3,−1]. The magnitudes of the
    // extreme roots are (√5−1)/2 and (√13+1)/2 on both signed halves.
    let p = family(&[(1, 0), (0, 1), (-2, 1)])?;
    let search = Bounds::new(D::from(-3), D::from(3))?;
    let boxes = p.isolate_roots_at(&search, 24, 96)?;
    assert!(boxes.is_complete());
    assert_eq!(boxes.simple.len(), 2);
    for x in &boxes.simple {
        let r = p.refine_simple_root_at(x, 24, &D::ZERO, 16)?;
        geometry(&r, x, &D::ZERO, 16)?;
        assert_eq!(r.stop, Stop::Uncertainty);
        let (l, h) = r.bounds.as_bounds();
        let (a, b) = if h < &D::ZERO {
            (-h, -l)
        } else {
            (l.clone(), h.clone())
        };
        let (a, b) = (a.to_rational()?, b.to_rational()?);
        assert!(&a * &a + a < Rational::ONE);
        assert!(&b * &b - b > Rational::from_integer(3));
        // 1.68 < (√13 − √5 + 2)/2 < 1.69.
        assert!(r.minimum_width < D::new(168, 2));
        assert!(r.width > D::new(169, 2));
    }
    Ok(())
}

#[test]
fn unproved_inputs_and_limits() -> Test {
    let domain = Bounds::new(-D::ONE, D::ONE)?;
    let f = family(&[(1, 0), (0, 0)])?;
    for precision in [0, Context::MAX_PRECISION + 1, usize::MAX] {
        assert_eq!(
            f.refine_simple_root_at(&domain, precision, &D::ONE, 0),
            Err(RealError::Limit)
        );
    }
    assert_eq!(
        f.refine_simple_root_at(&domain, 4097, &D::ZERO, 1)?
            .bounds,
        Bounds::singleton(D::ZERO)?
    );
    for (t, e) in [
        (-D::ONE, ConversionError::Invalid),
        (D::NAN, ConversionError::NonFinite),
        (D::INFINITY, ConversionError::NonFinite),
    ] {
        assert_eq!(
            f.refine_simple_root_at(&domain, 24, &t, 0),
            Err(RealError::Arithmetic(e))
        );
    }
    for p in [
        family(&[])?,
        family(&[(1, 0), (0, 0), (0, 0)])?,
        family(&[(1, 0), (0, 2)])?,
        family(&[(1, 1), (0, 0)])?,
    ] {
        assert_eq!(
            p.refine_simple_root_at(&domain, 16, &D::from(5), 8),
            Err(RealError::Unresolved)
        );
    }
    let absent = Bounds::new(D::ONE, D::from(2))?;
    assert_eq!(
        f.refine_simple_root_at(&absent, 16, &D::ONE, 8),
        Err(RealError::Domain)
    );
    let endpoint = Bounds::new(-D::ONE, D::ZERO)?;
    let r = f.refine_simple_root_at(&endpoint, 4096, &D::ZERO, 0)?;
    assert_eq!(r.bounds, Bounds::singleton(D::ZERO)?);
    assert_eq!(r.steps, 0);

    // A midpoint across this exponent gap may exceed the alignment
    // budget. Whether or not the box contracts, the proof must survive.
    let a = D::from_parts(true, 1u8.into(), MAX_EXPONENT - 1)?;
    let b = D::from_parts(false, 1u8.into(), 1 - MAX_EXPONENT)?;
    let wide = Bounds::new(a, b)?;
    let r = f.refine_simple_root_at(&wide, 16, &D::ZERO, 8)?;
    assert!(wide.encloses(r.bounds.clone()));
    assert!(r.bounds.contains_zero());
    assert_eq!(r.minimum_width, D::ZERO);
    assert!((1..=8).contains(&r.steps));
    assert_eq!(r.stop == Stop::Tolerance, r.width.is_zero());
    assert_ne!(r.stop, Stop::Uncertainty);
    Ok(())
}
