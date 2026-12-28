//! Disk witnesses from prescribed Gaussian integer roots.
use super::{Complex, D, P, RealError, Test, Z, point, rect};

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
