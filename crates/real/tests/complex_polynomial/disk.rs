//! Disk witnesses from prescribed Gaussian integer roots.
use numkit_real::DiskRefinementStop as Stop;

use super::{Complex, D, P, Q, RealError, Test, Z, point, rect};

fn center(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

// Multiply out the linear factors with ordinary small integer pairs.
fn coefficients(roots: &[(i32, i32)]) -> Test<Vec<Z>> {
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
    for p in [0, 4097, usize::MAX] {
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
    for p in [0, 4097, usize::MAX] {
        let answer = f.count_roots_in_disk_at(&c, &D::ONE, p);
        assert_eq!(answer, Err(RealError::Limit));
    }
    Ok(())
}
