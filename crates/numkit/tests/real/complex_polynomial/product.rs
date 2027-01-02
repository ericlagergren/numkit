//! Exact residuals of finite complex products on a closed Cartesian box.
use super::{Gaussian, P, Q, RealError, Test, check, point, rect, samples};

#[test]
fn independent_discarded_terms_and_full_product() -> Test {
    // A = az² + z + c, B = z² + ez + i. Let a, c, e and z
    // independently visit their centers and all four corners.
    let a = rect("-0.25", "0.25", "0.1", "0.1")?;
    let c = rect("1", "0.25", "-0.7", "0.3")?;
    let e = rect("0.1", "0.2", "1", "0.125")?;
    let domain = rect("0.25", "0.75", "-0.5", "0.5")?;
    let left = P::new(&[a.clone(), point(1, 0)?, c.clone()])?;
    let right = P::new(&[point(1, 0)?, e.clone(), point(0, 1)?])?;
    let a_points = samples(&a)?;
    let c_points = samples(&c)?;
    let e_points = samples(&e)?;
    let z_points = samples(&domain)?;
    let one = Gaussian::new(Q::ONE, Q::ZERO);
    let i = Gaussian::new(Q::ZERO, Q::ONE);
    for p in [1, 6, 24] {
        for order in 0..=4 {
            let model = left.truncated_product_on(&right, order, &domain, p)?;
            assert_eq!(model.domain(), &domain);
            let retained = left.mul_truncated_at(&right, order, p)?;
            assert_eq!(model.polynomial(), &retained);
            let full = model.bounds_at(p)?;
            for a in &a_points {
                for c in &c_points {
                    for e in &e_points {
                        let terms = [c * &i, &i + c * e, a * &i + e + c, a * e + &one, a.clone()];
                        for z in &z_points {
                            let z2 = z * z;
                            let f = a * &z2 + z + c;
                            let g = &z2 + e * z + &i;
                            check(&full, &(f * g))?;
                            let mut power = one.clone();
                            let mut tail = Gaussian::new(Q::ZERO, Q::ZERO);
                            for (k, coefficient) in terms.iter().enumerate() {
                                if k > order {
                                    tail += coefficient * &power;
                                }
                                power *= z;
                            }
                            check(model.tail(), &tail)?;
                        }
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn signed_components_and_asymmetric_degrees() -> Test {
    let one = point(1, 0)?;
    let i = point(0, 1)?;
    let p = P::new(&[one.clone(), one])?;
    let m = p.truncated_product_on(&p, 1, &i, 12)?;
    assert_eq!(m.tail(), &point(-1, 0)?);
    assert_eq!(m.bounds_at(12)?, point(0, 2)?);
    let m = p.truncated_product_on(&p, 1, &point(1, 1)?, 12)?;
    assert_eq!(m.tail(), &point(0, 2)?);
    let constant = P::new(&[point(2, 0)?])?;
    for (a, b) in [(&p, &constant), (&constant, &p)] {
        let m = a.truncated_product_on(b, 0, &i, 12)?;
        assert_eq!(m.tail(), &point(0, 2)?);
        assert_eq!(m.bounds_at(12)?, point(2, 2)?);
    }
    Ok(())
}

#[test]
fn degree_128_zero_and_exact_domain_checks() -> Test {
    let zero = point(0, 0)?;
    let mut coefficients = vec![zero.clone(); 65];
    coefficients[0] = point(1, 0)?;
    coefficients[64] = point(1, 0)?;
    let f = P::new(&coefficients)?;
    let m = f.truncated_product_on(&f, 64, &point(0, 1)?, 8)?;
    assert_eq!(m.tail(), &point(1, 0)?);
    assert_eq!(m.bounds_at(8)?, point(4, 0)?);
    let m = f.truncated_product_on(&f, 0, &zero, 8)?;
    assert_eq!(m.tail(), &zero);
    assert_eq!(m.bounds_at(8)?, point(1, 0)?);

    let domain = rect("0", "1", "0", "1")?;
    let empty = P::new(&[])?;
    let m = f.truncated_product_on(&empty, 0, &domain, 8)?;
    assert_eq!(m.tail(), &zero);
    assert_eq!(m.bounds_on(&point(1, -1)?, 8)?, zero);
    let outside = rect("1", "1e-20", "0", "0")?;
    assert_eq!(m.bounds_on(&outside, 1), Err(RealError::Domain));
    assert_eq!(m.bounds_at(0), Err(RealError::Limit));
    for (order, p) in [(65, 1), (usize::MAX, 1), (0, 0), (0, usize::MAX)] {
        assert_eq!(
            f.truncated_product_on(&empty, order, &domain, p),
            Err(RealError::Limit)
        );
    }
    Ok(())
}
