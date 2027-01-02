//! Exact Gaussian antiderivatives and oriented segments.
use super::{Complex, D, Gaussian, P, Q, RealError, Test, check, point, rect, samples};

fn endpoint(x: i32, y: i32) -> Complex<D> {
    Complex::new(D::from(x), D::from(y))
}

fn g(x: i128, y: i128) -> Gaussian {
    Gaussian::new(Q::from_integer(x), Q::from_integer(y))
}

#[test]
fn every_degree_in_both_directions() -> Test {
    let a = endpoint(1, -2);
    let b = endpoint(-2, 3);
    let (u, v) = (g(1, -2), g(-2, 3));
    let mut left = u.clone();
    let mut right = v.clone();
    let mut terms = vec![point(2, -1)?];
    for degree in 0..=64 {
        let f = P::new(&terms)?;
        // Direct difference of exact antiderivative values.
        let delta = g(2, -1) * (&right - &left);
        let exact = delta.checked_div(&g(degree + 1, 0))?;
        let reverse = -&exact;
        for p in [1, 16, 55] {
            check(&f.integral_between(&a, &b, p)?, &exact)?;
            check(&f.integral_between(&b, &a, p)?, &reverse)?;
        }
        left *= &u;
        right *= &v;
        terms.push(point(0, 0)?);
    }
    Ok(())
}

#[test]
fn uncertain_coefficients_remain_fixed() -> Test {
    // Integral of az² + bz + c from 0 to 1+i.
    let a = rect("0", "0.25", "0", "0.125")?;
    let b = rect("0.5", "0.2", "-0.3", "0.5")?;
    let c = rect("-1", "0.3", "2", "0.25")?;
    let f = P::new(&[a.clone(), b.clone(), c.clone()])?;
    let a_points = samples(&a)?;
    let b_points = samples(&b)?;
    let c_points = samples(&c)?;
    let third = g(-2, 2).checked_div(&g(3, 0))?;
    for p in [1, 8, 32] {
        let value = f.integral_between(&endpoint(0, 0), &endpoint(1, 1), p)?;
        for a in &a_points {
            for b in &b_points {
                for c in &c_points {
                    let target = a * &third + b * g(0, 1) + c * g(1, 1);
                    check(&value, &target)?;
                }
            }
        }
    }
    Ok(())
}

#[test]
fn cancellation_and_short_segments() -> Test {
    let zero = point(0, 0)?;
    let mut terms = vec![zero.clone(); 64];
    terms[0] = point(2, -1)?;
    let f = P::new(&terms)?;
    let a = endpoint(-2, 3);
    let b = endpoint(2, -3);
    assert_eq!(f.integral_between(&a, &b, 5)?, zero);
    assert_eq!(f.integral_between(&a, &a, 5)?, zero);
    assert_eq!(P::new(&[])?.integral_between(&a, &b, 5)?, zero);

    // Subtract exact endpoints before any rounding of their common part.
    let left = Complex::new("1e40".parse()?, "-1e40".parse()?);
    let right = Complex::new(
        "10000000000000000000000000000000000000001".parse()?,
        "-10000000000000000000000000000000000000002".parse()?,
    );
    let constant = P::new(&[point(1, 0)?])?;
    assert_eq!(constant.integral_between(&left, &right, 2)?, point(1, -2)?);
    Ok(())
}

#[test]
fn invalid_coordinates_and_precision() -> Test {
    let empty = P::new(&[])?;
    let a = endpoint(1, 1);
    for bad in [D::NAN, D::INFINITY, -D::INFINITY] {
        let invalid = Complex::new(D::ZERO, bad);
        assert_eq!(
            empty.integral_between(&invalid, &a, 8),
            Err(RealError::Domain)
        );
        assert_eq!(
            empty.integral_between(&a, &invalid, 8),
            Err(RealError::Domain)
        );
    }
    for p in [0, 4097, usize::MAX] {
        assert_eq!(empty.integral_between(&a, &a, p), Err(RealError::Limit));
    }
    Ok(())
}

#[test]
fn triangular_path_with_independent_polynomial_pieces() -> Test {
    // On the three oriented edges integrate az² + b, cz and d.
    let a = rect("0", "0.25", "0", "0.125")?;
    let b = rect("0.5", "0.2", "-0.3", "0.5")?;
    let c = rect("-1", "0.3", "2", "0.25")?;
    let d = rect("1", "0.125", "-2", "0.25")?;
    let mut pieces = [
        P::new(&[a.clone(), point(0, 0)?, b.clone()])?,
        P::new(&[c.clone(), point(0, 0)?])?,
        P::new(core::slice::from_ref(&d))?,
    ];
    let mut path = [
        endpoint(1, 1),
        endpoint(-2, 3),
        endpoint(-1, -2),
        endpoint(1, 1),
    ];
    let (u, v, w) = (g(1, 1), g(-2, 3), g(-1, -2));
    let cube = |z: &Gaussian| z * z * z;
    let third = (cube(&v) - cube(&u)).checked_div(&g(3, 0))?;
    let half = (&w * &w - &v * &v).checked_div(&g(2, 0))?;
    let first = &v - &u;
    let last = &u - &w;
    let (a, b) = (samples(&a)?, samples(&b)?);
    let (c, d) = (samples(&c)?, samples(&d)?);
    for p in [1, 16, 36] {
        let direct = P::integral_along(&path, &pieces, p)?;
        path.reverse();
        pieces.reverse();
        let reverse = P::integral_along(&path, &pieces, p)?;
        path.reverse();
        pieces.reverse();
        for i in &a {
            for j in &b {
                for k in &c {
                    for l in &d {
                        let target = i * &third + j * &first + k * &half + l * &last;
                        check(&direct, &target)?;
                        let negative = -&target;
                        check(&reverse, &negative)?;
                    }
                }
            }
        }
    }
    Ok(())
}

#[test]
fn nonzero_closed_path_and_repeated_vertices() -> Test {
    let a = endpoint(0, 0);
    let b = endpoint(1, 1);
    let f = P::new(&[point(1, 0)?])?;
    let g = P::new(&[point(0, 1)?])?;
    let path = [a.clone(), b.clone(), a.clone()];
    let pieces = [f.clone(), g.clone()];
    // (1+i) − i(1+i) = 2.
    for p in [1, 16, 4096] {
        assert_eq!(P::integral_along(&path, &pieces, p)?, point(2, 0)?);
    }
    let repeated = [a.clone(), b.clone(), b, a.clone()];
    let split = [f.clone(), P::new(&[point(8, 2)?])?, g];
    assert_eq!(P::integral_along(&repeated, &split, 16)?, point(2, 0)?);
    let zero = point(0, 0)?;
    assert_eq!(P::integral_along(&[a], &[], 16)?, zero);
    assert_eq!(P::integral_along(&path, &[f.clone(), f], 16)?, zero);

    // Reusing a coefficient box still permits independent choices per edge.
    let uncertain = P::new(&[rect("1", "0.5", "0", "0")?])?;
    let choices = [uncertain.clone(), uncertain];
    let result = P::integral_along(&path, &choices, 16)?;
    assert!(result.contains(&endpoint(1, 1)));
    assert!(result.contains(&endpoint(-1, -1)));
    Ok(())
}

#[test]
fn maximum_path_and_guarded_cancellation() -> Test {
    let vertices: Vec<_> = (0..=64).map(|x| endpoint(x, 0)).collect();
    let mut pieces = vec![P::new(&[point(1, 0)?])?; 64];
    let mut terms = vec![point(0, 0)?; 65];
    terms[0] = point(1, 0)?;
    pieces[0] = P::new(&terms)?;
    let exact = g(63, 0) + g(1, 0).checked_div(&g(65, 0))?;
    check(&P::integral_along(&vertices, &pieces, 24)?, &exact)?;

    let big = P::new(&[rect("1e20", "0", "0", "0")?])?;
    let small = P::new(&[point(1, 0)?])?;
    let neg = P::new(&[rect("-1e20", "0", "0", "0")?])?;
    let sum = P::integral_along(&vertices[..4], &[big, small, neg], 1)?;
    assert_eq!(sum, point(1, 0)?);
    Ok(())
}

#[test]
fn path_shape_precision_and_domain() -> Test {
    let a = endpoint(0, 0);
    let invalid = Complex::new(D::ZERO, D::NAN);
    let empty = P::new(&[])?;
    let domain = Err(RealError::Domain);
    assert_eq!(P::integral_along(&[], &[], 16), domain);
    assert_eq!(
        P::integral_along(core::slice::from_ref(&invalid), &[], 16),
        domain
    );
    let path = [a.clone(), invalid, a.clone()];
    let pieces = [empty.clone(), empty.clone()];
    assert_eq!(P::integral_along(&path, &pieces, 16), domain);
    let mismatch = [a.clone(), a.clone()];
    assert_eq!(P::integral_along(&mismatch, &pieces, 16), domain);
    let vertices = vec![a; 66];
    let pieces = vec![empty; 65];
    let limit = Err(RealError::Limit);
    assert_eq!(P::integral_along(&vertices, &pieces, 16), limit);
    assert_eq!(P::integral_along(&vertices[..65], &pieces, 16), limit);
    assert_eq!(P::integral_along(&vertices, &pieces[..64], 16), limit);
    for p in [0, 4097, usize::MAX] {
        assert_eq!(P::integral_along(&vertices[..1], &[], p), limit);
    }
    Ok(())
}
