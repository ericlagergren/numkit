//! Disk witnesses from prescribed Gaussian integer roots.
use numkit::real::DiskRefinementStop as Stop;

use super::{Complex, D, P, Q, RealError, Test, Z, point, rect};

fn center(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

// Multiply out the linear factors with ordinary small integer pairs.
pub(super) fn coefficients(roots: &[(i32, i32)]) -> Test<Vec<Z>> {
    let mut a = vec![(1, 0)];
    for &(r, s) in roots {
        a.push((0, 0));
        for j in (1..a.len()).rev() {
            let (x, y) = a[j - 1];
            a[j].0 -= x * r - y * s;
            a[j].1 -= x * s + y * r;
        }
    }
    a.into_iter().map(|(x, y)| point(x, y)).collect()
}

#[test]
fn prescribed_cubics_including_repeated_roots() -> Test {
    let near = [(-1, 0), (0, 0), (1, -1), (0, 1)];
    for (x, y) in [(0, 0), (2, -3), (-1, 4)] {
        let c = center(x, y);
        for a in near {
            for b in near {
                for far in [(-100, 0), (0, 120), (100, 100)] {
                    let roots = [a, b, far].map(|(u, v)| (x + u, y + v));
                    let f = P::new(&coefficients(&roots)?)?;
                    for (r, d) in [(1, 10), (8, 1), (512, 1)] {
                        let radius = if d == 10 { D::new(1, 1) } else { D::from(r) };
                        let mut count = 0_usize;
                        for (u, v) in roots {
                            let dist = ((u - x).pow(2) + (v - y).pow(2)) * d * d;
                            assert_ne!(dist, r * r);
                            if dist < r * r {
                                count += 1;
                            }
                        }
                        let answer = f.count_roots_in_disk_at(&c, &radius, 16)?;
                        assert_eq!(answer, Some(count));
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn quartic_cluster_under_uncertainty() -> Test {
    let mut a = coefficients(&[(2, -2), (3, -1), (131, 254), (-125, -2)])?;
    let c = center(3, -2);
    let r = D::from(8);
    let exact = P::new(&a)?;
    assert_eq!(exact.count_roots_in_disk_at(&c, &r, 16)?, Some(2));
    assert_eq!(a[4], point(-319564, -1112)?);
    a[4] = rect("-319564", "1", "-1112", "1")?;
    let uncertain = P::new(&a)?;
    assert_eq!(uncertain.count_roots_in_disk_at(&c, &r, 16)?, Some(2));
    Ok(())
}

#[test]
fn uncertain_degree_and_strict_boundary() -> Test {
    let c = center(0, 0);
    let zero = point(0, 0)?;
    let one = point(1, 0)?;
    // az² + z always has one root at zero even when a = 0.
    let a = rect("0", "1", "0", "1")?;
    let f = P::new(&[a.clone(), one.clone(), zero])?;
    assert_eq!(f.count_roots_in_disk_at(&c, &D::new(25, 2), 24)?, Some(1));
    assert_eq!(f.count_roots_in_disk_at(&c, &D::from(2), 24)?, None);
    // Equality occurs for a genuine boundary root and also for a
    // polynomial whose two roots have modulus sqrt(2).
    let boundary = P::new(&[one.clone(), one.clone()])?;
    let loose = P::new(&[one.clone(), one.clone(), point(2, 0)?])?;
    for p in [boundary, loose, P::new(&[a])?, P::new(&[])?] {
        assert_eq!(p.count_roots_in_disk_at(&c, &D::ONE, 24)?, None);
    }
    let constant = P::new(&[one])?;
    assert_eq!(constant.count_roots_in_disk_at(&c, &D::ONE, 1)?, Some(0));
    Ok(())
}

#[test]
fn precision_retry_and_maximum_degree() -> Test {
    let c = center(0, 0);
    let tiny = rect("1.000000000000000000000000000001", "0", "0", "0")?;
    let linear = P::new(&[point(1, 0)?, tiny])?;
    assert_eq!(linear.count_roots_in_disk_at(&c, &D::ONE, 8)?, None);
    assert_eq!(linear.count_roots_in_disk_at(&c, &D::ONE, 80)?, Some(0));
    let mut terms = vec![point(0, 0)?; 65];
    terms[0] = point(1, 0)?;
    terms[64] = rect("0", "0.7", "0", "0.7")?;
    let high = P::new(&terms)?;
    assert_eq!(high.count_roots_in_disk_at(&c, &D::ONE, 24)?, Some(64));
    Ok(())
}

#[test]
fn retain_last_certified_disk_on_failed_halving() -> Test {
    let c = center(0, 0);
    let f = P::new(&coefficients(&[(0, 0), (1, 0)])?)?;
    let report = f
        .refine_root_disk_at(&c, &D::from(3), 8, 16)?
        .ok_or("missing cluster")?;
    assert_eq!(report.count, 2);
    assert_eq!(report.radius, D::new(15, 1));
    assert_eq!(report.halvings, 1);
    assert_eq!(
        report.stop,
        Stop::FewerRoots {
            radius: D::new(75, 2),
            count: 1,
        }
    );
    // Both a boundary root and an uncertain input prevent the next cut.
    for a in [point(-1, 0)?, rect("-1", "0.25", "0", "0")?] {
        let linear = P::new(&[point(1, 0)?, a])?;
        let report = linear
            .refine_root_disk_at(&c, &D::from(8), 8, 16)?
            .ok_or("missing linear root")?;
        assert_eq!(report.count, 1);
        assert_eq!(report.radius, D::from(2));
        assert_eq!(report.halvings, 2);
        assert_eq!(report.stop, Stop::Inconclusive { radius: D::ONE });
        assert_eq!(linear.refine_root_disk_at(&c, &D::ONE, 8, 16)?, None);
    }
    Ok(())
}

#[test]
fn fixed_center_budgets_and_empty_disks() -> Test {
    let c = center(1, -2);
    let f = P::new(&coefficients(&[(1, -2), (1, -2), (1, -2)])?)?;
    for budget in [0, 1, 8, 64] {
        let report = f
            .refine_root_disk_at(&c, &D::ONE, budget, 80)?
            .ok_or("missing repeated root")?;
        assert_eq!(report.count, 3);
        assert_eq!(report.halvings, budget);
        assert_eq!(report.stop, Stop::Budget);
        let scale = Q::from_integer(1_i128 << budget);
        assert_eq!(report.radius.to_rational()? * scale, Q::from_integer(1));
    }
    let outside = center(10, -2);
    let empty = f
        .refine_root_disk_at(&outside, &D::ONE, 4, 24)?
        .ok_or("missing exclusion")?;
    assert_eq!(empty.stop, Stop::Empty);
    assert_eq!(empty.radius, D::ONE);
    assert_eq!(empty.count, 0);
    assert_eq!(empty.halvings, 0);
    Ok(())
}

#[test]
fn directed_subnormal_trials_and_resolution() -> Test {
    let c = center(0, 0);
    let f = P::new(&[point(1, 0)?, point(0, 0)?])?;
    // At two digits the smallest subnormal has exponent −10¹⁸.
    // Downward halving visits 5, 2, 1 units and rejects zero.
    let least = "1e-1000000000000000000".parse::<D>()?;
    let start = "5e-1000000000000000000".parse::<D>()?;
    let report = f
        .refine_root_disk_at(&c, &start, 8, 2)?
        .ok_or("missing subnormal disk")?;
    assert_eq!(report.count, 1);
    assert_eq!(report.halvings, 2);
    assert_eq!(report.stop, Stop::Resolution);
    assert_eq!(report.radius, least);
    // One digit can no longer certify a positive lower term magnitude.
    assert_eq!(f.refine_root_disk_at(&c, &least, 8, 1)?, None);
    Ok(())
}

#[test]
fn refinement_limits_even_when_no_trial_is_needed() -> Test {
    let c = center(0, 0);
    let f = P::new(&[])?;
    let limit = Err(RealError::Limit);
    for budget in [65, usize::MAX] {
        assert_eq!(f.refine_root_disk_at(&c, &D::ONE, budget, 8), limit);
    }
    for p in [0, usize::MAX] {
        assert_eq!(f.refine_root_disk_at(&c, &D::ONE, 0, p), limit);
    }
    let invalid = Err(RealError::Domain);
    for r in [D::ZERO, -D::ZERO, -D::ONE, D::NAN, D::INFINITY] {
        assert_eq!(f.refine_root_disk_at(&c, &r, 0, 16), invalid);
    }
    let bad = Complex::new(D::INFINITY, D::ZERO);
    assert_eq!(f.refine_root_disk_at(&bad, &D::ONE, 0, 16), invalid);
    Ok(())
}

#[test]
fn invalid_inputs_checked_even_for_zero() -> Test {
    let f = P::new(&[])?;
    let c = center(0, 0);
    let bad = Err(RealError::Domain);
    for x in [D::NAN, D::INFINITY, -D::INFINITY] {
        let re = Complex::new(x.clone(), D::ZERO);
        let im = Complex::new(D::ZERO, x.clone());
        assert_eq!(f.count_roots_in_disk_at(&re, &D::ONE, 16), bad);
        assert_eq!(f.count_roots_in_disk_at(&im, &D::ONE, 16), bad);
        assert_eq!(f.count_roots_in_disk_at(&c, &x, 16), bad);
    }
    for r in [D::ZERO, -D::ONE] {
        assert_eq!(f.count_roots_in_disk_at(&c, &r, 16), bad);
    }
    for p in [0, usize::MAX] {
        let answer = f.count_roots_in_disk_at(&c, &D::ONE, p);
        assert_eq!(answer, Err(RealError::Limit));
    }
    Ok(())
}

mod clusters;

fn disk(x: i32, y: i32, radius: i32) -> (Complex<D>, D) {
    (center(x, y), D::from(radius))
}

#[test]
fn complete_and_partial_quartic_covers() -> Test {
    let mut a = coefficients(&[(2, -2), (3, -1), (131, 254), (-125, -2)])?;
    a[4] = rect("-319564", "1", "-1112", "1")?;
    let f = P::new(&a)?;
    let disks = [disk(3, -2, 8), disk(131, 254, 1), disk(-125, -2, 1)];
    let full = f.certify_root_cover_at(&disks, 24)?;
    assert_eq!(full.counts, [Some(2), Some(1), Some(1)]);
    assert!(full.disjoint && full.complete);
    let partial = f.certify_root_cover_at(&disks[..2], 24)?;
    assert_eq!(partial.counts, [Some(2), Some(1)]);
    assert!(partial.disjoint && !partial.complete);
    Ok(())
}

#[test]
fn overlaps_and_boundary_preserve_individual_results() -> Test {
    let f = P::new(&coefficients(&[(-2, 0), (2, 0)])?)?;
    // Even though each sum is two, the closed disks coincide, touch
    // or overlap. Duplicate disks would count one root twice.
    for disks in [
        [disk(-2, 0, 1), disk(-2, 0, 1)],
        [disk(-2, 0, 2), disk(2, 0, 2)],
        [disk(-2, 0, 3), disk(2, 0, 3)],
    ] {
        let report = f.certify_root_cover_at(&disks, 16)?;
        assert_eq!(report.counts, [Some(1), Some(1)]);
        assert!(!report.disjoint && !report.complete);
    }
    let unit = P::new(&coefficients(&[(-1, 0), (1, 0)])?)?;
    let touching = [disk(-1, 0, 1), disk(1, 0, 1)];
    let report = unit.certify_root_cover_at(&touching, 16)?;
    assert_eq!(report.counts, [Some(1), Some(1)]);
    assert!(!report.disjoint && !report.complete);

    let boundary = [disk(0, 0, 2), disk(10, 0, 1)];
    let report = f.certify_root_cover_at(&boundary, 16)?;
    assert_eq!(report.counts, [None, Some(0)]);
    assert!(report.disjoint && !report.complete);

    let r = "1.99999999999999999999999999".parse::<D>()?;
    let close = [(center(-2, 0), r.clone()), (center(2, 0), r)];
    let coarse = f.certify_root_cover_at(&close, 8)?;
    assert_eq!(coarse.counts, [Some(1), Some(1)]);
    assert!(!coarse.disjoint && !coarse.complete);
    assert!(f.certify_root_cover_at(&close, 40)?.complete);
    Ok(())
}

#[test]
fn repeated_roots_empty_disks_and_uncertain_degree() -> Test {
    let f = P::new(&coefficients(&[(1, 0), (1, 0), (-2, 0)])?)?;
    let disks = [disk(1, 0, 1), disk(-2, 0, 1), disk(10, 0, 1)];
    let report = f.certify_root_cover_at(&disks, 24)?;
    assert_eq!(report.counts, [Some(2), Some(1), Some(0)]);
    assert!(report.disjoint && report.complete);
    let touching = (Complex::new(D::new(225, 2), D::ZERO), D::new(25, 2));
    let overlap = [disk(1, 0, 1), disk(-2, 0, 1), touching];
    let report = f.certify_root_cover_at(&overlap, 24)?;
    assert_eq!(report.counts, [Some(2), Some(1), Some(0)]);
    assert!(!report.disjoint && !report.complete);

    // The leading box permits a linear or a quadratic polynomial.
    let a = rect("0", "1", "0", "1")?;
    let uncertain = P::new(&[a, point(1, 0)?, point(0, 0)?])?;
    let small = [(center(0, 0), D::new(25, 2))];
    let report = uncertain.certify_root_cover_at(&small, 16)?;
    assert_eq!(report.counts, [Some(1)]);
    assert!(report.disjoint && !report.complete);
    Ok(())
}

#[test]
fn cover_limits_and_empty_inputs() -> Test {
    let constant = P::new(&[point(1, 0)?])?;
    let empty = P::new(&[])?;
    assert!(constant.certify_root_cover_at(&[], 16)?.complete);
    assert!(!empty.certify_root_cover_at(&[], 16)?.complete);
    let maybe_zero = P::new(&[rect("1", "1", "0", "0")?])?;
    assert!(!maybe_zero.certify_root_cover_at(&[], 16)?.complete);
    let report = empty.certify_root_cover_at(&[disk(0, 0, 1)], 16)?;
    assert_eq!(report.counts, [None]);
    assert!(!report.complete);

    let mut disks: Vec<_> = (0..64).map(|i| disk(4 * i, 0, 1)).collect();
    let report = constant.certify_root_cover_at(&disks, 16)?;
    assert_eq!(report.counts, [Some(0); 64]);
    assert!(report.disjoint && report.complete);
    disks.push(disk(260, 0, 1));
    let limit = Err(RealError::Limit);
    assert_eq!(constant.certify_root_cover_at(&disks, 16), limit);
    assert_eq!(constant.certify_root_cover_at(&[], 0), limit);
    assert!(constant.certify_root_cover_at(&[], 4097)?.complete);
    let invalid = [disk(0, 0, 1), disk(2, 0, 0)];
    let domain = Err(RealError::Domain);
    assert_eq!(constant.certify_root_cover_at(&invalid, 16), domain);
    Ok(())
}

#[test]
fn shuffled_centers_and_unequal_separations() -> Test {
    let roots = [(0, 0), (1, 0), (2, 0), (3, 0), (100, 0)];
    let f = P::new(&coefficients(&roots)?)?;
    let centers = [100, 1, 3, 0, 2].map(|x| center(x, 0));
    // At 100 the higher terms exceed the linear one at 97/4.
    // At half that radius the linear term dominates.
    assert_eq!(f.certify_simple_roots_at(&centers, 0, 24)?, None);
    for budget in [1, 8] {
        let radii = f
            .certify_simple_roots_at(&centers, budget, 24)?
            .ok_or("missing certificate")?;
        let quarter = D::new(25, 2);
        assert_eq!(radii[0], D::new(12125, 3));
        assert_eq!(radii[1..], vec![quarter; 4]);
        let disks: Vec<_> = centers.iter().cloned().zip(radii).collect();
        let report = f.certify_root_cover_at(&disks, 24)?;
        assert!(report.complete);
        assert_eq!(report.counts, [Some(1); 5]);
    }
    Ok(())
}

#[test]
fn approximate_centers_and_uncertain_coefficients() -> Test {
    // z² + c with c in a small square around −1. At both centers
    // the linear term dominates on the initial circle of radius 1/2.
    let c = rect("-1", "0.01", "0", "0.01")?;
    let f = P::new(&[point(1, 0)?, point(0, 0)?, c])?;
    let centers = [1, -1].map(|x| Complex::new(D::from(x), D::new(1, 1)));
    for budget in [0, 8] {
        let result = f.certify_simple_roots_at(&centers, budget, 24)?;
        assert_eq!(result, Some(vec![D::new(5, 1); 2]));
    }

    // A lone center has no neighbor. For P(z) = 2z − 6 − 8i the
    // origin has residual magnitude ten and root distance five.
    let linear = P::new(&[point(2, 0)?, point(-6, -8)?])?;
    let at_zero = linear.certify_simple_roots_at(&[center(0, 0)], 0, 24)?;
    let at_root = linear.certify_simple_roots_at(&[center(3, 4)], 1, 24)?;
    assert_eq!(at_zero, Some(vec![D::from(10)]));
    assert_eq!(at_root, Some(vec![D::ONE]));
    Ok(())
}

#[test]
fn no_certificate_for_ambiguous_or_missing_roots() -> Test {
    let centers = [center(-1, 0), center(1, 0)];
    let simple = P::new(&coefficients(&[(-1, 0), (1, 0)])?)?;
    let duplicate = [center(1, 0), center(1, 0)];
    assert_eq!(simple.certify_simple_roots_at(&duplicate, 8, 16)?, None);
    assert_eq!(simple.certify_simple_roots_at(&centers[..1], 8, 16)?, None);
    let repeated = P::new(&coefficients(&[(1, 0), (1, 0)])?)?;
    let uncertain = P::new(&[rect("0", "1", "0", "0")?, point(1, 0)?, point(0, 0)?])?;
    for f in [repeated, uncertain] {
        assert_eq!(f.certify_simple_roots_at(&centers, 8, 16)?, None);
    }

    // Roots 1 and −n/10000. The negative root lies on or just outside
    // the initial disk of radius 0.5 about −1. No retry may recover it.
    for n in [15000, 15001] {
        let f = P::new(&[point(10000, 0)?, point(n - 10000, 0)?, point(-n, 0)?])?;
        for budget in [0, 1, 8] {
            assert_eq!(f.certify_simple_roots_at(&centers, budget, 24)?, None);
        }
    }
    Ok(())
}

#[test]
fn constant_families_limits_and_vanishing_separation() -> Test {
    let constant = P::new(&[point(0, 2)?])?;
    let empty = P::new(&[])?;
    let maybe_zero = P::new(&[rect("0", "0", "1", "1")?])?;
    assert_eq!(
        constant.certify_simple_roots_at(&[], 0, 4096)?,
        Some(vec![])
    );
    assert_eq!(empty.certify_simple_roots_at(&[], 8, 1)?, None);
    assert_eq!(maybe_zero.certify_simple_roots_at(&[], 8, 1)?, None);
    let limit = Err(RealError::Limit);
    let too_many = vec![center(0, 0); 65];
    assert_eq!(empty.certify_simple_roots_at(&too_many, 0, 16), limit);
    for (budget, p) in [(9, 1), (usize::MAX, 1), (0, 0), (0, usize::MAX)] {
        assert_eq!(empty.certify_simple_roots_at(&[], budget, p), limit);
    }
    for x in [D::INFINITY, -D::INFINITY, D::NAN] {
        let z = Complex::new(x, D::ZERO);
        let result = empty.certify_simple_roots_at(&[z], 0, 16);
        assert_eq!(result, Err(RealError::Domain));
    }
    let least = "1e-1000000000000000000".parse::<D>()?;
    let close = [center(0, 0), Complex::new(D::ZERO, least)];
    let quadratic = P::new(&coefficients(&[(0, 0), (0, 1)])?)?;
    assert_eq!(quadratic.certify_simple_roots_at(&close, 8, 2)?, None);
    Ok(())
}

#[test]
fn one_sweep_moves_complex_seeds_and_certifies_against_original() -> Test {
    // z² − 2i has roots ±(1+i). The initial radius one misses both.
    let f = P::new(&coefficients(&[(1, 1), (-1, -1)])?)?;
    let seeds = [center(2, 2), center(-2, -2)];
    assert_eq!(f.correct_simple_roots_at(&seeds, 0, 8, 24)?, None);
    let disks = f
        .correct_simple_roots_at(&seeds, 1, 0, 24)?
        .ok_or("missing corrected disks")?;
    assert_eq!(disks.len(), 2);
    for ((z, r), sign) in disks.iter().zip([1, -1]) {
        assert_eq!(z.re, D::new(sign * 125, 2));
        assert_eq!(z.im, z.re);
        assert_eq!(r, &D::new(625, 3));
    }
    let report = f.certify_root_cover_at(&disks, 24)?;
    assert!(report.complete);
    assert_eq!(report.counts, [Some(1), Some(1)]);

    // An already certified set is returned unchanged even with no steps.
    let exact = [center(-1, -1), center(1, 1)];
    let result = f.correct_simple_roots_at(&exact, 0, 0, 24)?;
    let initial = exact.map(|z| (z, D::new(5, 1)));
    assert_eq!(result, Some(initial.to_vec()));
    Ok(())
}

#[test]
fn stationary_seed_sweep_budget_and_all_coefficients() -> Test {
    let f = P::new(&coefficients(&[(1, 0), (-1, 0)])?)?;
    let seeds = [center(1, 0), Complex::new(D::new(-25, 1), D::ZERO)];
    let disks = f
        .correct_simple_roots_at(&seeds, 1, 0, 24)?
        .ok_or("stationary seed stopped a sweep")?;
    assert_eq!(disks[0].0, seeds[0]);
    assert_eq!(disks[1].0.re, D::new(-145, 2));

    // Newton starts at ±8. The third sweep first brings both centers
    // inside absolute value two, where their initial disks certify.
    let wide = [center(8, 0), center(-8, 0)];
    assert_eq!(f.correct_simple_roots_at(&wide, 2, 0, 24)?, None);
    let disks = f
        .correct_simple_roots_at(&wide, 3, 0, 24)?
        .ok_or("missing third sweep")?;
    assert!(f.certify_root_cover_at(&disks, 24)?.complete);

    // The derivative at each initial seed is exact but the correction
    // is a box. Recheck the certificate against the entire family.
    let c = rect("-1", "0.01", "0", "0.01")?;
    let family = P::new(&[point(1, 0)?, point(0, 0)?, c])?;
    let seeds = [center(-2, 0), center(2, 0)];
    let disks = family
        .correct_simple_roots_at(&seeds, 1, 0, 24)?
        .ok_or("missing family cover")?;
    let report = family.certify_root_cover_at(&disks, 24)?;
    assert!(report.complete);
    assert_eq!(report.counts, [Some(1), Some(1)]);
    Ok(())
}

#[test]
fn repeated_roots_singular_sweeps_collisions_and_stagnation() -> Test {
    let f = P::new(&coefficients(&[(1, 0), (-1, 0)])?)?;
    // The second seed has zero derivative. No partial update escapes.
    let singular = [center(3, 0), center(0, 0)];
    let duplicate = [center(2, 0), center(2, 0)];
    // Both Newton steps land at 1.25.
    let collide = [center(2, 0), Complex::new(D::new(5, 1), D::ZERO)];
    for seeds in [singular, duplicate, collide] {
        assert_eq!(f.correct_simple_roots_at(&seeds, 8, 8, 24)?, None);
    }
    let symmetric = [center(-1, 0), center(1, 0)];
    let repeated = P::new(&coefficients(&[(0, 0), (0, 0)])?)?;
    let retry = repeated.correct_simple_roots_at(&symmetric, 8, 8, 24)?;
    assert_eq!(retry, None);
    // At ±1 the corrections for z² + [−2, 0] are centered at zero.
    let a = rect("-1", "1", "0", "0")?;
    let broad = P::new(&[point(1, 0)?, point(0, 0)?, a])?;
    assert_eq!(broad.correct_simple_roots_at(&symmetric, 8, 8, 24)?, None);
    Ok(())
}

#[test]
fn validate_newton_limits_before_accepting_or_skipping_iterations() -> Test {
    let empty = P::new(&[])?;
    let one = P::new(&[point(1, 0)?])?;
    let a = rect("0", "1", "0", "0")?;
    let uncertain = P::new(&[a, point(1, 0)?])?;
    assert_eq!(one.correct_simple_roots_at(&[], 8, 8, 4096)?, Some(vec![]));
    assert_eq!(empty.correct_simple_roots_at(&[], 8, 8, 1)?, None);
    let seed = [center(1, 0)];
    assert_eq!(uncertain.correct_simple_roots_at(&seed, 8, 8, 24)?, None);
    assert_eq!(one.correct_simple_roots_at(&seed, 8, 8, 24)?, None);
    let limit = Err(RealError::Limit);
    let excessive = one.correct_simple_roots_at(&[], usize::MAX, 8, 1);
    assert_eq!(excessive, limit);
    for (steps, budget, p) in [(9, 0, 1), (0, 9, 1), (0, 0, 0), (8, 8, usize::MAX)] {
        assert_eq!(one.correct_simple_roots_at(&[], steps, budget, p), limit);
    }
    let too_many = vec![center(0, 0); 65];
    assert_eq!(one.correct_simple_roots_at(&too_many, 0, 0, 16), limit);
    let bad = [Complex::new(D::ZERO, D::NAN)];
    let invalid = Err(RealError::Domain);
    assert_eq!(one.correct_simple_roots_at(&bad, 0, 0, 16), invalid);
    Ok(())
}
