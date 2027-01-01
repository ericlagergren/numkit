//! Exact factor counts against the rectangular winding certificate.
use numkit::real::Bounds;

use super::{D, P, RealError, Test, disk::coefficients, point, rect};

fn span(lo: i32, hi: i32) -> Test<Bounds> {
    Ok(Bounds::new(D::from(lo), D::from(hi))?)
}

#[test]
fn winding_sign_rotations_and_global_budget() -> Test {
    let unit = span(-1, 1)?;
    for (x, y) in [(1, 0), (0, 1), (-1, 0), (0, -1)] {
        let linear = P::new(&[point(x, y)?, point(0, 0)?])?;
        assert_eq!(
            linear.count_roots_in_rectangle_at(&unit, &unit, 0, 8)?,
            Some(1)
        );
        let square = P::new(&[point(x, y)?, point(0, 0)?, point(0, 0)?])?;
        // On each edge z² needs four quarter-edges. For instance
        // (x−i)² with 0 ≤ x ≤ 1 meets both axes, but its two halves
        // stay in Re < 0 and Im < 0, respectively.
        assert_eq!(
            square.count_roots_in_rectangle_at(&unit, &unit, 11, 8)?,
            None
        );
        assert_eq!(
            square.count_roots_in_rectangle_at(&unit, &unit, 12, 8)?,
            Some(2)
        );
    }
    Ok(())
}

#[test]
fn known_gaussian_factors_and_multiplicities() -> Test {
    let inside = |x, (lo, hi)| lo < 2 * x && 2 * x < hi;
    let grid = [(-1, -1), (0, 0), (0, 1), (0, 2), (1, 0)];
    for a in grid {
        for b in grid {
            let roots = [a, b, (0, 0)];
            let p = P::new(&coefficients(&roots)?)?;
            let half = |(a, b): (i32, i32)| {
                Bounds::new(D::new(i128::from(5 * a), 1), D::new(i128::from(5 * b), 1))
            };
            for (re, im) in [
                ((-3, 3), (-3, 3)),
                ((-1, 1), (-3, 5)),
                ((1, 3), (-1, 1)),
                ((-3, -1), (-3, 1)),
                ((-5, 3), (1, 5)),
            ] {
                let count = roots
                    .iter()
                    .filter(|&&(x, y)| inside(x, re) && inside(y, im))
                    .count();
                let actual = p.count_roots_in_rectangle_at(&half(re)?, &half(im)?, 256, 16)?;
                assert_eq!(actual, Some(count), "{roots:?} {re:?} {im:?}");
            }
        }
    }
    Ok(())
}

#[test]
fn maximum_degree_and_higher_winding() -> Test {
    let unit = span(-1, 1)?;
    let mut terms = vec![point(0, 0)?; 65];
    terms[0] = point(1, 0)?;
    let eighth = P::new(&terms[..9])?;
    assert_eq!(
        eighth.count_roots_in_rectangle_at(&unit, &unit, 1024, 16)?,
        Some(8)
    );
    // The roots of z⁶⁴ − 1 all have modulus one.
    terms[64] = point(-1, 0)?;
    let full = P::new(&terms)?;
    let small = Bounds::new(D::new(-2, 1), D::new(2, 1))?;
    assert_eq!(
        full.count_roots_in_rectangle_at(&small, &small, 0, 16)?,
        Some(0)
    );
    Ok(())
}

#[test]
fn high_multiplicities_in_the_unit_square() -> Test {
    let unit = span(-1, 1)?;
    for (n, splits) in [(16, 124), (64, 508)] {
        let mut terms = vec![point(0, 0)?; n + 1];
        terms[0] = point(1, 0)?;
        let p = P::new(&terms)?;
        // On a square with half-side one, 2n equal pieces per
        // edge suffice at this precision. That is 4(2n−1) splits.
        assert_eq!(
            p.count_roots_in_rectangle_at(&unit, &unit, splits, 20)?,
            Some(n)
        );
    }
    Ok(())
}

#[test]
fn uncertain_terms_and_boundary_roots() -> Test {
    let unit = span(-1, 1)?;
    let mut terms = vec![point(0, 0)?; 17];
    terms[0] = rect("1", "0.001", "0", "0.001")?;
    terms[16] = rect("0", "0.01", "0", "0.01")?;
    let p = P::new(&terms)?;
    // The constant contributes at most 0.02 on a boundary where
    // the leading monomial has modulus at least 0.999.
    assert_eq!(
        p.count_roots_in_rectangle_at(&unit, &unit, 124, 20)?,
        Some(16)
    );
    terms[16] = rect("-1", "0.01", "0", "0.01")?;
    let touching = P::new(&terms)?;
    assert_eq!(
        touching.count_roots_in_rectangle_at(&unit, &unit, 124, 20)?,
        None
    );
    Ok(())
}

#[test]
fn coefficient_majorant_overflow_still_allows_bisection() -> Test {
    // The leading coefficient has a finite real and imaginary part
    // but their sum overflows. Ordinary boxes suffice on this square.
    let x = D::from_parts(false, 6u8.into(), numkit::MAX_EXPONENT)?;
    let a = numkit::Ball::new(x, D::ZERO)?;
    let mut terms = vec![point(0, 0)?; 9];
    terms[0] = numkit::Complex::new(a.clone(), a);
    let p = P::new(&terms)?;
    let side = Bounds::new(D::new(-1, 1), D::new(1, 1))?;
    assert_eq!(p.count_roots_in_rectangle_at(&side, &side, 0, 20)?, None);
    assert_eq!(
        p.count_roots_in_rectangle_at(&side, &side, 1024, 20)?,
        Some(8)
    );
    Ok(())
}

#[test]
fn radius_covers_the_far_endpoint_after_rounding() -> Test {
    let x = Bounds::new(D::ONE, D::new(11, 1))?;
    let y = span(0, 1)?;
    let mut terms = vec![point(0, 0)?; 9];
    terms[0] = rect("0", "1e-8", "0", "0")?;
    terms[7] = point(1, 0)?;
    let mut cx = numkit::Context::new(1)?;
    let axis = numkit::Ball::from_interval_with(x.clone(), &mut cx)?;
    // The exact half-width is 0.05. The represented center 1 needs
    // radius 0.1, or the boundary root at 1.09 could be missed.
    assert_eq!(axis.center(), &D::ONE);
    assert_eq!(axis.radius(), &D::new(1, 1));
    terms[8] = rect("-1.09", "0", "0", "0")?;
    let p = P::new(&terms)?;
    assert_eq!(p.count_roots_in_rectangle_at(&x, &y, 64, 1)?, None);
    assert_eq!(p.count_roots_in_rectangle_at(&x, &y, 64, 20)?, None);
    Ok(())
}

#[test]
fn roots_on_edges_corners_and_split_points() -> Test {
    let b = span(-2, 2)?;
    for root in [
        (-2, -2),
        (2, 2),
        (-2, 2),
        (2, -2),
        (2, 0),
        (-2, 1),
        (1, 2),
        (0, -2),
    ] {
        let p = P::new(&coefficients(&[root, root])?)?;
        assert_eq!(p.count_roots_in_rectangle_at(&b, &b, 16, 12)?, None);
    }
    Ok(())
}

#[test]
fn uncertain_degree_and_zero_assignments() -> Test {
    let b = span(-1, 1)?;
    let z = point(0, 0)?;
    let small = rect("0", "0.1", "0", "0.1")?;
    let crossing = rect("0", "1", "0", "0")?;
    // a z² + z + c can drop to a linear polynomial. Both uncertain
    // contributions together are smaller than one on the boundary.
    let p = P::new(&[small.clone(), point(1, 0)?, small.clone()])?;
    assert_eq!(p.count_roots_in_rectangle_at(&b, &b, 0, 16)?, Some(1));
    let q = P::new(&[point(1, 0)?, crossing.clone()])?;
    assert_eq!(q.count_roots_in_rectangle_at(&b, &b, 16, 16)?, None);
    let no_roots = P::new(&[small.clone(), z, point(3, 0)?])?;
    assert_eq!(
        no_roots.count_roots_in_rectangle_at(&b, &b, 0, 16)?,
        Some(0)
    );
    for p in [P::new(&[])?, P::new(&[small, crossing])?] {
        assert_eq!(p.count_roots_in_rectangle_at(&b, &b, 1024, 16)?, None);
    }
    Ok(())
}

#[test]
fn non_progress_and_validation_before_shortcuts() -> Test {
    let narrow = Bounds::new(D::ONE, D::new(11, 1))?;
    let p = P::new(&[point(1, 0)?, rect("-1.05", "0", "-1.05", "0")?])?;
    // At a single digit the midpoint 1.05 rounds to an endpoint.
    assert_eq!(
        p.count_roots_in_rectangle_at(&narrow, &narrow, 1024, 1)?,
        None
    );
    assert_eq!(
        p.count_roots_in_rectangle_at(&narrow, &narrow, 0, 8)?,
        Some(1)
    );
    let degenerate = Bounds::singleton(D::ZERO)?;
    for constant in [P::new(&[])?, P::new(&[point(1, 0)?])?] {
        for (x, y) in [(&narrow, &degenerate), (&degenerate, &narrow)] {
            assert_eq!(
                constant.count_roots_in_rectangle_at(x, y, 0, 8),
                Err(RealError::Domain)
            );
        }
        for (splits, digits) in [(0, 0), (0, usize::MAX), (1025, 8), (usize::MAX, usize::MAX)] {
            assert_eq!(
                constant.count_roots_in_rectangle_at(&narrow, &narrow, splits, digits),
                Err(RealError::Limit)
            );
        }
    }
    let fixed = P::new(&[point(1, 0)?])?;
    assert_eq!(
        fixed.count_roots_in_rectangle_at(&narrow, &narrow, 1024, 4096)?,
        Some(0)
    );
    Ok(())
}
