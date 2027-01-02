//! Independent clustered roots, two strict boundaries and rounded radii.

use super::{D, P, RealError, Test, center, coefficients, disk, point, rect};

#[test]
fn upward_tripling_cannot_drop_a_neighbor() -> Test {
    // z⁴ − 1.1z has one root at zero and three of modulus (1.1)^(1/3).
    // Each lies strictly beyond 1 and strictly inside 3 × 0.345 = 1.035.
    assert!(1035_i64.pow(3) * 10 > 11 * 1000_i64.pow(3));
    let zero = point(0, 0)?;
    let a = rect("-1.1", "0", "0", "0")?;
    let f = P::new(&[point(1, 0)?, zero.clone(), zero.clone(), a, zero])?;
    let c = center(0, 0);
    // At two digits both downward and nearest rounding give 1.0.
    assert_eq!(f.count_roots_in_disk_at(&c, &D::ONE, 2)?, Some(1));
    let disks = [(c, D::new(345, 3))];
    let result = f.certify_root_clusters_at(&disks, 2)?;
    assert_eq!(result.cover().counts, [Some(1)]);
    assert_eq!(result.expanded_disks(), [(D::new(11, 1), Some(4))]);
    assert_eq!(result.cluster_size(0), None);
    assert!(!result.is_complete());
    Ok(())
}

#[test]
fn exact_clusters_with_repeated_and_distinct_roots() -> Test {
    let near = [(-1, 0), (0, 0), (1, -1), (0, 1)];
    for (x, y) in [(-3, 4), (2, -1)] {
        for a in near {
            for b in near {
                for far in [(80, 0), (0, 100)] {
                    let roots = [a, b, far].map(|(u, v)| (x + u, y + v));
                    let f = P::new(&coefficients(&roots)?)?;
                    let circles = [(x, y, 4), (roots[2].0, roots[2].1, 1)];
                    let disks = circles.map(|(u, v, r)| disk(u, v, r));
                    let result = f.certify_root_clusters_at(&disks, 16)?;
                    assert!(result.is_complete());
                    for (i, (u, v, r)) in circles.into_iter().enumerate() {
                        // Independent integer geometry, counting repeated
                        // factors once per occurrence.
                        let mut count = 0;
                        for (s, t) in roots {
                            let d = (s - u).pow(2) + (t - v).pow(2);
                            assert!(d < r * r || d > 9 * r * r);
                            if d < r * r {
                                count += 1;
                            }
                        }
                        assert_eq!(result.cluster_size(i), Some(count));
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn uncertain_coefficients_and_incomplete_coverage() -> Test {
    let mut a = coefficients(&[(2, -2), (3, -1), (131, 254), (-125, -2)])?;
    a[4] = rect("-319564", "1", "-1112", "1")?;
    let f = P::new(&a)?;
    let disks = [disk(3, -2, 8), disk(131, 254, 1), disk(-125, -2, 1)];
    let full = f.certify_root_clusters_at(&disks, 24)?;
    assert!(full.is_complete());
    assert_eq!(full.cover(), &f.certify_root_cover_at(&disks, 24)?);
    assert_eq!(full.cluster_size(0), Some(2));
    assert_eq!(full.cluster_size(1), Some(1));
    assert_eq!(full.cluster_size(2), Some(1));
    assert_eq!(full.cluster_size(3), None);
    assert_eq!(full.cluster_size(usize::MAX), None);
    let partial = f.certify_root_clusters_at(&disks[..1], 24)?;
    assert!(!partial.is_complete());
    assert_eq!(partial.cluster_size(0), Some(2));

    // A variable degree prevents a proof of completeness. A local
    // cluster can still be certified uniformly for each coefficient.
    let lead = rect("0", "1", "0", "1")?;
    let family = P::new(&[lead, point(1, 0)?, point(0, 0)?])?;
    let tiny = [(center(0, 0), D::new(1, 1))];
    let report = family.certify_root_clusters_at(&tiny, 24)?;
    assert_eq!(report.cluster_size(0), Some(1));
    assert!(!report.is_complete());
    Ok(())
}

#[test]
fn strict_boundaries_and_nonempty_annuli() -> Test {
    let f = P::new(&coefficients(&[(0, 0), (3, 0)])?)?;
    // The second root is on the outer boundary, strictly inside
    // the annulus, or on the inner boundary, respectively.
    for (r, inner, outer) in [
        (1, Some(1), None),
        (2, Some(1), Some(2)),
        (3, None, Some(2)),
    ] {
        let disks = [disk(0, 0, r), (center(3, 0), D::new(5, 1))];
        let report = f.certify_root_clusters_at(&disks, 16)?;
        assert_eq!(report.cover().counts, [inner, Some(1)]);
        assert_eq!(report.expanded_disks()[0], (D::from(3 * r), outer));
        assert_eq!(report.cluster_size(0), None);
        assert_eq!(report.cluster_size(1), Some(1));
        assert_eq!(report.cover().complete, r < 3);
        assert!(!report.is_complete());
    }
    Ok(())
}

#[test]
fn only_the_original_disks_must_be_disjoint() -> Test {
    let f = P::new(&coefficients(&[(-2, 0), (2, 0)])?)?;
    let disks = [disk(-2, 0, 1), disk(2, 0, 1)];
    // The expanded disks of radius three overlap, with no shared roots.
    assert!(f.certify_root_clusters_at(&disks, 16)?.is_complete());
    let duplicates = [disk(-2, 0, 1), disk(-2, 0, 1)];
    let report = f.certify_root_clusters_at(&duplicates, 16)?;
    assert_eq!(report.cluster_size(0), Some(1));
    assert_eq!(report.cluster_size(1), Some(1));
    assert!(!report.is_complete());
    Ok(())
}

#[test]
fn empty_disks_and_empty_families() -> Test {
    let linear = P::new(&[point(1, 0)?, point(0, 0)?])?;
    // The original empty disk is disjoint but its expanded circle
    // contains the root on its boundary. This does not lose coverage.
    let disks = [disk(0, 0, 1), disk(3, 0, 1)];
    let report = linear.certify_root_clusters_at(&disks, 16)?;
    assert_eq!(report.cover().counts, [Some(1), Some(0)]);
    assert_eq!(report.expanded_disks()[1].1, None);
    assert_eq!(report.cluster_size(1), None);
    assert!(report.is_complete());

    let constant = P::new(&[point(1, 0)?])?;
    assert!(constant.certify_root_clusters_at(&[], 1)?.is_complete());
    let zero = P::new(&[])?;
    assert!(!zero.certify_root_clusters_at(&[], 1)?.is_complete());
    let uncertain = P::new(&[rect("0", "1", "0", "1")?])?;
    let unresolved = uncertain.certify_root_clusters_at(&disks, 16)?;
    assert_eq!(unresolved.cover().counts, [None, None]);
    assert_eq!(unresolved.cluster_size(0), None);
    assert!(!unresolved.is_complete());
    Ok(())
}

#[test]
fn disk_and_precision_budgets_are_checked_first() -> Test {
    let p = P::new(&[point(1, 0)?])?;
    let mut disks: Vec<_> = (0..64).map(|i| disk(i * 3, 0, 1)).collect();
    assert!(p.certify_root_clusters_at(&disks, 16)?.is_complete());
    disks.push(disk(0, 0, 1));
    let limit = Err(RealError::Limit);
    assert_eq!(p.certify_root_clusters_at(&disks, 16), limit);
    assert_eq!(p.certify_root_clusters_at(&[], 0), limit);
    assert!(p.certify_root_clusters_at(&[], 4097)?.is_complete());
    let invalid = [(center(0, 0), D::NAN)];
    assert_eq!(
        p.certify_root_clusters_at(&invalid, 16),
        Err(RealError::Domain)
    );
    Ok(())
}
