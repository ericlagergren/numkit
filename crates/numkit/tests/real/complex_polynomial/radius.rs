//! Strict root radii checked against exact Gaussian and scaled witnesses.
use super::{Complex, D, P, Q, RealError, Test, point, rect, samples};

fn center(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

fn radius(f: &P, c: &Complex<D>, p: usize) -> Test<D> {
    Ok(f.root_radius_at(c, p)?.ok_or("missing radius")?)
}

#[test]
fn prescribed_quadratics_and_arbitrary_centers() -> Test {
    let roots = [(-8, 5), (0, 0), (2, -3), (6, 7)];
    for (a, b) in roots {
        for (u, v) in roots {
            let f = P::new(&[
                point(1, 0)?,
                point(-a - u, -b - v)?,
                point(a * u - b * v, a * v + b * u)?,
            ])?;
            for (x, y) in [(0, 0), (2, -3), (-1, 4)] {
                for p in [1, 16] {
                    let r = radius(&f, &center(x, y), p)?.to_rational()?;
                    let square = &r * &r;
                    for (re, im) in [(a, b), (u, v)] {
                        let norm = (re - x).pow(2) + (im - y).pow(2);
                        assert!(Q::from_integer(norm.into()) < square);
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn uncertain_complex_coefficients() -> Test {
    // a z² + b. The real projection of a contains zero, but the
    // imaginary projection proves a positive lower modulus bound.
    let a = rect("0", "1", "2", "1")?;
    let b = rect("-3", "1", "0", "1")?;
    let f = P::new(&[a.clone(), point(0, 0)?, b.clone()])?;
    for p in [1, 24] {
        let r = radius(&f, &center(0, 0), p)?.to_rational()?;
        let square = &r * &r;
        let fourth = &square * &square;
        for x in samples(&a)? {
            for y in samples(&b)? {
                // Every root has |z|⁴ = |b/a|².
                assert!(y.checked_div(&x)?.norm_sqr() < fourth);
            }
        }
    }
    Ok(())
}

#[test]
fn translated_cluster_and_signed_ceilings() -> Test {
    // (z − (2+3i))² − 10⁻⁴⁰. Translation leaves a tiny constant.
    let constant = format!("-5.{}1", "0".repeat(39));
    let f = P::new(&[
        point(1, 0)?,
        point(-4, -6)?,
        rect(&constant, "0", "12", "0")?,
    ])?;
    let origin = center(0, 0);
    assert!(radius(&f, &origin, 60)? > D::from(3));
    let r = radius(&f, &center(2, 3), 60)?;
    assert!(r > D::new(1, 20) && r < D::new(1, 18));

    let mut terms = vec![point(0, 0)?; 65];
    terms[0] = point(1, 0)?;
    for (n, b, expected) in [
        (3, "1e-90", "2e-29"),
        (3, "1e90", "2e31"),
        (64, "1e-641", "2e-10"),
    ] {
        terms[n] = rect(b, "0", "0", "0")?;
        let p = P::new(&terms[..=n])?;
        assert_eq!(radius(&p, &origin, 16)?, expected.parse::<D>()?);
        terms[n] = point(0, 0)?;
    }
    let mixed = P::new(&[
        point(1, 0)?,
        point(0, 0)?,
        rect("1e-200", "0", "-1e-200", "0")?,
    ])?;
    assert_eq!(radius(&mixed, &origin, 16)?, D::new(3, 99));
    let linear = P::new(&[point(1, 0)?, point(-3, 0)?])?;
    assert_eq!(radius(&linear, &origin, 4096)?, D::from(4));
    Ok(())
}

#[test]
fn ratios_outside_the_working_range() -> Test {
    let origin = center(0, 0);
    let small = rect("1e-900000000000000000", "0", "0", "0")?;
    let large = rect("1e900000000000000000", "0", "0", "0")?;
    let zero = point(0, 0)?;
    let f = P::new(&[small.clone(), zero.clone(), large.clone()])?;
    let g = P::new(&[large.clone(), zero, small.clone()])?;
    let wide = "2e900000000000000001".parse::<D>()?;
    let narrow = "2e-899999999999999999".parse::<D>()?;
    assert_eq!(radius(&f, &origin, 16)?, wide);
    assert_eq!(radius(&g, &origin, 16)?, narrow);

    let tiny = P::new(&[large.clone(), small.clone()])?;
    let clamped = "2e-1000000000000000000".parse::<D>()?;
    assert_eq!(radius(&tiny, &origin, 2)?, clamped);
    let huge = P::new(&[small, large])?;
    let result = huge.root_radius_at(&origin, 16);
    assert!(matches!(result, Err(RealError::Arithmetic(_))));
    Ok(())
}

#[test]
fn degree_and_input_guards() -> Test {
    let c = center(1, 0);
    let zero = P::new(&[])?;
    let constant = P::new(&[point(-3, 2)?])?;
    let uncertain = P::new(&[rect("0", "1", "0", "1")?, point(1, 0)?])?;
    assert_eq!(zero.root_radius_at(&c, 24)?, None);
    assert_eq!(uncertain.root_radius_at(&c, 24)?, None);
    assert_eq!(constant.root_radius_at(&c, 24)?, Some(D::ONE));
    let repeated = P::new(&[point(1, 0)?, point(-2, 0)?, point(1, 0)?])?;
    assert_eq!(repeated.root_radius_at(&c, 24)?, Some(D::ONE));
    for p in [0, 4097, usize::MAX] {
        assert_eq!(zero.root_radius_at(&c, p), Err(RealError::Limit));
    }
    for bad in [D::NAN, D::INFINITY, -D::INFINITY] {
        let x = Complex::new(bad.clone(), D::ZERO);
        let y = Complex::new(D::ZERO, bad);
        assert_eq!(zero.root_radius_at(&x, 16), Err(RealError::Domain));
        assert_eq!(constant.root_radius_at(&y, 16), Err(RealError::Domain));
    }
    Ok(())
}
